# -*- coding: utf-8 -*-
import sys
import os
import re, copy
import pysam
import edlib
import logging
import subprocess
import scipy.special
from scipy.stats import fisher_exact as fisher
import math
import isartifactbyindel
import cruciformfilter_core
from bwaaligner import BwaAligner

md_divide = re.compile('([0-9]+|[\^A-Z]+)')
align_additionalEqualities = [("N", "A"), ("N", "G"), ("N", "C"), ("N", "T")]
#
# Class definitions
#
class realignment_filter:

    def __init__(self,
                referenceGenome,
                tumor_min_mismatch,
                normal_max_mismatch,
                search_length,
                score_difference,
                blat,
                header_flag,
                max_depth,
                exclude_sam_flags,
                mapping_quality,
                base_quality,
                mutation_cluster,
                removedup_byumi,
                removedup_duplex,
                removedup_thres,
                cruciform_filter,
                cruciform_search_window,
                cruciform_min_matchrate,
                calc_as_xs,
                search_length_indel,
                realignment_algorithm,
                skip_realignment,
                only_realignment,
                debug_mode
                ):
                
        self.reference_genome      =  referenceGenome
        self.tumor_min_mismatch    =  tumor_min_mismatch
        self.normal_max_mismatch   =  normal_max_mismatch
        self.window                =  search_length
        self.score_difference      =  score_difference
        # Running blat takes time the most, but inevitable so far.
        self.blat_cmds             =  [blat, '-fine']
        self.header_flag           =  header_flag
        self.max_depth             =  max_depth
        self.exclude_sam_flags     =  exclude_sam_flags
        self.mapping_quality       =  mapping_quality
        self.base_quality          =  base_quality
        self.mutation_cluster      =  mutation_cluster
        self.removedup_byumi       =  removedup_byumi
        self.removedup_duplex      =  removedup_duplex
        self.removedup_thres       =  removedup_thres
        self.cruciform_filter      =  cruciform_filter
        self.cruciform_search_window =  cruciform_search_window
        self.cruciform_min_matchrate =  cruciform_min_matchrate
        self.calc_as_xs            =  calc_as_xs
        self.search_length_indel   =  search_length_indel
        self.realignment_algorithm =  realignment_algorithm
        self.skip_realignment      =  skip_realignment
        self.only_realignment      =  only_realignment
        self.debug_mode            =  debug_mode
        
        self.complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N',
                            'M':'N', 'R':'N', 'Y':'N', 'W':'N', 'K':'N', 'S':'N', 'B':'N'}
        self.target = re.compile( '([\+\-])([0-9]+)([ACGTNacgtn]+)' )
        self.remove_chr = re.compile( '\^.' )
        
        self.cruciformcore = cruciformfilter_core.cruciform_filter(self.reference_genome,
                                                                  self.cruciform_search_window,
                                                                  self.cruciform_min_matchrate,
                                                                  self.max_depth,
                                                                  self.exclude_sam_flags,
                                                                  self.mapping_quality,
                                                                  self.base_quality,
                                                                  self.removedup_byumi,
                                                                  self.removedup_thres,
                                                                  self.debug_mode
                                                                )
    
    ############################################################
    @staticmethod
    def math_log_fisher_pvalue(fisher_pvalue):

        val = float(0.0)
        if fisher_pvalue < 10**(-60):
            val = float(60.0)
        elif fisher_pvalue  > 1.0 - 10**(-10) :
            val = float(0.0)
        else:
            val = -math.log( fisher_pvalue, 10 )
                                                                
        return val

    @staticmethod
    def write_header(self, mode, hIN, hOUT):
        if mode == 'pair':
            newheader = '\t'.join(['readPairNum_tumor',  'variantPairNum_tumor',  'otherPairNum_tumor',
                                    'readPairNum_normal', 'variantPairNum_normal', 'otherPairNum_normal',
                                    'Num_tumor(mutcluster)', 'strandRatio_tumor(realignment)',
                                    'Num_mapq0_tumor', 'Rate_mapq0_tumor', 'variantPairNum_normal_allmapq',
                                    'P-value(fisher_realignment)', 'Num_Repeat', 'varNum_tumor_withindel',
                                    'indel_info', 'read_inv', 'read_notinv', 'average_AS-XS' ])
        else:
            newheader = '\t'.join(['readPairNum', 'variantPairNum', 'otherPairNum',
                                    'Num(mutcluster)', 'strandRatio(realignment)', 'Num_mapq0', 'Rate_mapq0',
                                    '10%_posterior_quantile(realignment)',
                                    'posterior_mean(realignment)',
                                    '90%_posterior_quantile(realignment)',
                                    'Num_Repeat', 'varNum_tumor_withindel', 'indel_info',
                                    'read_inv', 'read_notinv', 'average_AS-XS' ])
            
        header = hIN.readline().rstrip('\n')  
        print(header +"\t"+ newheader, hOUT=hOUT)

    @staticmethod
    def add_readNo_to_qname(read):
        if read.is_read1:
            return read.qname + '/1'
        else:
            return read.qname + '/2'
        
    @staticmethod
    def cvtBadQualToN(seq, quals, thres_qual):
        if thres_qual == 0:
            return seq
        
        return ''.join([x if q >= thres_qual else 'N' for x, q in zip(seq, quals)])
    
    ############################################################
    def getTwoReference(self, genome_fa, chr, start, end, ref, alt):
        # seq = ""
        # label = ','.join([chr, str(start), str(end), ref, alt])
        # range = chr + ":" + str(max(0,int(start) - self.window + 1)) +"-"+ str(int(end) + self.window)
        # for item in pysam.faidx(self.reference_genome, range):
        #     if item[0] == ">": continue
        #     seq = seq + item.rstrip('\n').upper()
        #     seq = seq.replace('>', '')
        #     seq = seq.replace(range, '')
            
        ref_seq = genome_fa.fetch(chr, max(0, start - self.window), end + self.window).upper()

        if ref == "-": #ins
            alt_seq = ref_seq[0:(self.window + 1)] + alt + ref_seq[-self.window:]
            ref_seq_onsite = ref_seq[self.window + 1 :]
        elif alt == "-": #del
            alt_seq = ref_seq[0:self.window] + ref_seq[-self.window:]
            ref_seq_onsite = ref_seq[self.window:]
        else: #SNV
            alt_seq = ref_seq[0:self.window] + alt + ref_seq[-self.window:]
            ref_seq_onsite = ref_seq[self.window:]

        return ref_seq, alt_seq, ref_seq_onsite
    
    def extractRead(self, bamfile, chr, start, end, ref, alt):
        window = self.search_length_indel
        #251122Fix
        reads_window = [read for read in list(bamfile.fetch(chr,max(0,start-window),end+window))
                                               if read.flag & self.exclude_sam_flags == 0]
        
        window = 3
        reads = [read for read in reads_window 
                        if read.reference_start < end+window and start-window < read.reference_end]
        
        return reads_window, reads

    def calc_mapq0(self, reads):
        n_reads       = len(reads)
        n_readsmapq0  = sum([read.mapping_quality == 0 for read in reads])
        rate_mapqual0 = '{0:.3f}'.format(float(n_readsmapq0) / n_reads) if n_reads != 0 else '0'
        
        return str(n_readsmapq0), rate_mapqual0
            
    def filterRead(self, reads_all):
        reads = [read for read in reads_all if read.mapping_quality >= self.mapping_quality]
    
        if ( self.removedup_duplex or self.removedup_byumi ) and len(reads) > 0:
            reads = self.removedupbyumi(reads)
            
        return reads
        
    def removedupbyumi(self, reads):
        if len(reads) == 0 or not reads[0].has_tag('ZA') or not reads[0].has_tag('RX'): return reads
        
        #markdup
        if reads[0].has_tag('ZA'):
            #####Fix:v0.3.0 20221114: UMIがあってremovedup_byumiがTrueの場合、①UMIが片方一致+そちら側の端が一致②反対側の端がTHRES_SHIFT以内　の場合、PCRerrorを伴ったduplicateとみなし、重複を削除する
            # isplusstrand = lambda x: x & 16 == 0
            try:
                isF2R1 = lambda x: x.flag & 144 not in (0, 144)
                readsinfo = [{'start_insert': read.pos if read.is_forward else read.aend + read.tlen,
                            'end_insert'  : read.pos + read.tlen if read.is_forward else read.aend,
                            'qname'       : read.qname,
                            'meanQ'       : sum(read.query_qualities) / float(len(read.query_qualities)),
                            'umi1'        : read.get_tag('ZA') if not isF2R1(read) else read.get_tag('ZB'),
                            'umi2'        : read.get_tag('ZB') if not isF2R1(read) else read.get_tag('ZA')}
                            for read in reads]
            except KeyError:
                #####Fix:v0.4.1 20251116: Some BAM files may have both reads with ZA and without ZA.
                return reads
                        
            readsinfo = sorted(readsinfo, key=lambda x: (x['umi1'], x['start_insert'], x['end_insert']))
            
            THRES_SHIFT = self.removedup_thres
            
            #startが一致してendが少しずれているもの
            tmp_umi1  = ''
            tmp_start = -100
            tmp_end   = -100
            tmp_meanQ = 0
            tmp_k     = -1
            isremain = [True] * len(readsinfo)
            for k, read in enumerate(readsinfo):
                if read['umi1']                 == tmp_umi1  and \
                   read['start_insert']         == tmp_start and \
                   read['end_insert'] - tmp_end <= THRES_SHIFT:
                   
                    if read['meanQ'] > tmp_meanQ:
                        isremain[tmp_k] = False
                        tmp_meanQ       = read['meanQ']
                        tmp_k           = k
                    else:
                        isremain[k]     = False
                   
                    tmp_end   = read['end_insert']
                else:
                    tmp_umi1  = read['umi1']
                    tmp_start = read['start_insert']
                    tmp_end   = read['end_insert']
                    tmp_meanQ = read['meanQ']
                    tmp_k     = k
                    
            readsinfo_rmdup = [x for x,y in zip(readsinfo, isremain) if y]
            readsinfo_rmdup = sorted(readsinfo_rmdup, key=lambda x: (x['umi2'], x['end_insert'], x['start_insert']))
                    
            #endが一致してstartが少しずれているもの
            tmp_umi2  = ''
            tmp_start = -100
            tmp_end   = -100
            tmp_meanQ = 0
            tmp_k     = -1
            isremain = [True] * len(readsinfo_rmdup)
            for k, read in enumerate(readsinfo_rmdup):
                if read['umi2']                     == tmp_umi2    and \
                   read['start_insert'] - tmp_start <= THRES_SHIFT and \
                   read['end_insert']               == tmp_end:
                   
                    if read['meanQ'] > tmp_meanQ:
                        isremain[tmp_k] = False
                        tmp_meanQ       = read['meanQ']
                        tmp_k           = k
                    else:
                        isremain[k]     = False
                   
                    tmp_start   = read['start_insert']
                else:
                    tmp_umi2  = read['umi2']
                    tmp_start = read['start_insert']
                    tmp_end   = read['end_insert']
                    tmp_meanQ = read['meanQ']
                    tmp_k     = k
                    
            readsinfo_rmdup = [x for x,y in zip(readsinfo_rmdup, isremain) if y]
            qnames_remain = [x['qname'] for x in readsinfo_rmdup]
            
            reads = [read for read in reads if read.qname in qnames_remain]

            return reads
            
        #consensus (note that markdup bam also has RX tag)
        elif reads[0].has_tag('RX'):
               
            # removedup_byumiがTrueの場合、
            # UMI一致+端がTHRES_SHIFT以内
            #　の場合、PCRerrorを伴ったduplicateとみなし、重複を削除する
            readsinfo = [{'start_insert': read.pos if read.is_forward else read.aend + read.tlen,
                          'end_insert'  : read.pos + read.tlen if read.is_forward else read.aend,
                          'qname'       : read.qname,
                          'meanQ'       : sum(read.query_qualities) / float(len(read.query_qualities)),
                          'umipair'     : read.get_tag('RX')}
                        for read in reads]
                        
            readsinfo = sorted(readsinfo, key=lambda x: (x['umipair'], x['start_insert'], x['end_insert']))
            
            THRES_SHIFT = self.removedup_thres
            
            tmp_umi   = ''
            tmp_start = -100
            tmp_end   = -100
            tmp_meanQ = 0
            tmp_k     = -1
            isremain = [True] * len(readsinfo)
            for k, read in enumerate(readsinfo):
                if read['umipair']                  == tmp_umi  and \
                   read['start_insert'] - tmp_start <= THRES_SHIFT and \
                   read['end_insert']   - tmp_end   <= THRES_SHIFT:
                   
                    if read['meanQ'] > tmp_meanQ:
                        isremain[tmp_k] = False
                        tmp_meanQ       = read['meanQ']
                        tmp_k           = k
                    else:
                        isremain[k]     = False
                   
                    tmp_end   = read['end_insert']
                else:
                    tmp_umi   = read['umipair']
                    tmp_start = read['start_insert']
                    tmp_end   = read['end_insert']
                    tmp_meanQ = read['meanQ']
                    tmp_k     = k
                    
            readsinfo_rmdup = [x for x,y in zip(readsinfo, isremain) if y]
            
            qnames_remain = [x['qname'] for x in readsinfo_rmdup]
            
            reads = [read for read in reads if read.qname in qnames_remain]

            return reads
        
    def writeRefAltSeq(self, ref_seq, alt_seq, label, output):
        with open(output, 'w') as hOUT:
            print(f'>{label}_ref', file=hOUT)
            print(ref_seq, file=hOUT)
            print(f'>{label}_alt', file=hOUT)
            print(alt_seq, file=hOUT)
        
    def writeRead(self, reads, output, cvtN=True):
        hOUT = open(output, 'w')    
        
        for k, read in enumerate(reads):
            tempSeq = read.seq
            
            #####Fix:v0.3.0 SNVの場合はbase quality が低いものはNに(indelだと予期しない結果になるため注意)
            if cvtN:
                tempSeq = self.cvtBadQualToN(tempSeq, read.query_qualities, self.base_quality)
            
            if self.realignment_algorithm == 'blat':
                # reverse read
                if read.flag & 16 != 0:
                    tempSeq = "".join(self.complement.get(base) for base in reversed(str(tempSeq)))

            print('>' + self.add_readNo_to_qname(read), file=hOUT)
            print(tempSeq, file=hOUT)
                
        hOUT.close()

    ############################################################
    @staticmethod
    def GetRepeatUnit(bases):
        if len(bases) == 1:
            return bases
        
        for k in range(1, int(len(bases)/2)+1):
            if len(bases) % k != 0: continue
            
            if bases[:-k] == bases[k:]:
                return bases[:k]
            
        return bases
        
    def isMicroSatellite(self, ref, alt, ref_seq_onsite):
            
        if ref == "-": #ins
            unit = self.GetRepeatUnit(alt)
        elif alt == "-": #del
            unit = self.GetRepeatUnit(ref)
        else: #SNV
            return '---'
            
        match = re.match(f'({unit})+', ref_seq_onsite)
        if match is None: return '---'
        
        assert match.end() % len(unit) == 0
        
        n_repeat = f'{unit}:' + str( int( match.end() / len(unit) ) )
        
        if len(ref_seq_onsite) < match.end() + len(unit):
            n_repeat = '>' + n_repeat
        
        return n_repeat
            
    ############################################################
    def countmutationofread(self, start, end, ref, alt, read):
        
        pairs = read.get_aligned_pairs(True)               
        MD_split = md_divide.findall(read.get_tag('MD'))
        
        mut_pos = []
        pos_now = 0
        for MD in MD_split:
            if MD[0] == '^': continue #deletion
            
            if MD.isdigit():
                pos_now += int(MD)
                
            else: #variant bases
                mut_pos += [pair[1] for pair in pairs[pos_now : pos_now + len(MD)]]
                pos_now += len(MD)
                
        if ref == '-': #ins
            mut_pos = [x for x in mut_pos if x < start - 1 or x > end + 1 ]
        else: #SNV, del   
            mut_pos = [x for x in mut_pos if x < start - 2 or x > end + 1 ]
        
        # For debugging. Even if this condition is not met, there is no major problem
        # assert len(pairs) == pos_now
                
        return len(mut_pos)
        
    ############################################################
    def summarizeRefAlt(self, inputPsl, start, end, ref, alt, reads, doescount_mc=True):
        qname_readswithn = [self.add_readNo_to_qname(read) for read in reads]
        
        # Split for each qname first.
        qnames         = []
        lines_forqname = {}
        hIN = open(inputPsl, 'r')
        for line in hIN:
            F = line.rstrip('\n').split('\t')
            if F[0].isdigit() == False: continue
            
            qname = F[9][:-2]
            if qname not in qnames:
                qnames.append(qname)
                lines_forqname[qname] = [line]
            else:
                lines_forqname[qname].append(line)
                
        hIN.close()
                
        # In _mc, calculate reads excluding unreliable reads with many mutations.
        # If one of the pair reads is "ref" and the other is "alt", the read is counted as "other".
        readsOther = []
        readsAlt   = []
        readsRef   = []
        readsOther_mc = []
        readsAlt_mc   = []
        readsRef_mc   = []
        strand_alt = [0, 0] #( +, - )
                
        for qname in qnames:
        
            lines_qname = lines_forqname[qname]
            qnames_with_nth = [x.split('\t')[9] for x in lines_qname]
            
            n_other = 0
            n_alt   = 0
            n_ref   = 0
            n_other_mc = 0
            n_alt_mc   = 0
            n_ref_mc   = 0
            
            for qname_with_nth in set(qnames_with_nth):
                read = reads[ qname_readswithn.index( qname_with_nth ) ]
                flags = format(int(read.flag), "#014b")[:1:-1]
                    
                if doescount_mc:
                    if self.countmutationofread(start, end, ref, alt, read) >= self.mutation_cluster:
                        flag_mc = True
                    else:
                        flag_mc = False
                
                flag_reverse = True if flags[4] == "1" else False
                
                lines = [line for line, q in zip(lines_qname, qnames_with_nth) if q == qname_with_nth]
                
                if len(lines) < 2: continue
                
                scores_ref  = [-1000]
                scores_alt  = [-1000]
                
                for k, line in enumerate(lines):
                    F = line.rstrip('\n').split('\t')
                    
                    x = F[18].split(',')
                    y = F[19].split(',') # not used
                    z = F[20].split(',')
                    
                    number_of_mismatch = int(F[3])
                
                    for i in range(1, int(F[17])):
                    
                        lz = int(z[i]) - int(z[i - 1]) - int(x[i - 1]) 
                        if (lz > 0): number_of_mismatch += lz

                    score  = int(F[0]) - number_of_mismatch
                    if F[13][-3:] == 'alt':
                        scores_alt.append(score)
                    elif F[13][-3:] == 'ref':
                        scores_ref.append(score)
                
                sort_score = sorted(scores_alt + scores_ref, reverse=True)
                if len(lines) >= 3 and sort_score[1] - sort_score[2] <= self.score_difference:
                    continue
                    
                if max(scores_alt) == max(scores_ref) and max(scores_ref) != -1000:
                    n_other += 1
                    if doescount_mc and not flag_mc:
                        n_other_mc += 1
                        
                elif max(scores_alt) >  max(scores_ref):
                    n_alt   += 1
                    if doescount_mc and not flag_mc:
                        n_alt_mc += 1
                        
                    if flag_reverse:
                        strand_alt[1] += 1
                    else:
                        strand_alt[0] += 1
                        
                elif max(scores_alt) <  max(scores_ref):
                    n_ref   += 1
                    if doescount_mc and not flag_mc:
                        n_ref_mc += 1
                        
            if   n_ref == 0 and n_alt == 0 and n_other > 0:
                readsOther.append(qname)
            elif n_ref >  0 and n_alt >  0:
                readsOther.append(qname)
            elif n_ref >  0 and n_alt == 0:
                readsRef.append(qname)
            elif n_ref == 0 and n_alt >  0:
                readsAlt.append(qname)
                
            if doescount_mc:
                if   n_ref_mc == 0 and n_alt_mc == 0 and n_other_mc > 0:
                    readsOther_mc.append(qname)
                elif n_ref_mc >  0 and n_alt_mc >  0:
                    readsOther_mc.append(qname)
                elif n_ref_mc >  0 and n_alt_mc == 0:
                    readsRef_mc.append(qname)
                elif n_ref_mc == 0 and n_alt_mc >  0:
                    readsAlt_mc.append(qname)
                                
        if sum(strand_alt) != 0:
            strand_ratio = '{0:.3f}'.format(strand_alt[0] / float( strand_alt[0] + strand_alt[1] ))
        else:
            strand_ratio = '---'
            
        if doescount_mc:
            return( readsRef,    readsAlt,    readsOther,
                    readsRef_mc, readsAlt_mc, readsOther_mc, strand_ratio )
        else:
            return( readsRef,    readsAlt,    readsOther, strand_ratio )
    
    ############################################################
    def blat_read_count(self, reads, chr, start, end, ref, alt, ref_seq, alt_seq, output, doescount_mc=True, cvtN=True):
        
        label = ','.join([str(x) for x in [chr, start, end, ref, alt]])
        
        self.writeRefAltSeq(ref_seq, alt_seq, label, output + ".tmp.refalt.fa")
        self.writeRead(reads, output + ".tmp.fa", cvtN)
                    
        with open(os.devnull, 'w') as FNULL:
            subprocess.check_call(
                self.blat_cmds + [output + ".tmp.refalt.fa", output + ".tmp.fa", output + ".tmp.psl"], 
                stdout = FNULL, stderr = subprocess.STDOUT)
        
        if doescount_mc:
            qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, \
            qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc, strand_ratio = \
                self.summarizeRefAlt(output + ".tmp.psl", start, end, ref, alt, reads, doescount_mc)
                
            return qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, \
                    qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc, strand_ratio
        else:
            qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, strand_ratio = \
                self.summarizeRefAlt(output + ".tmp.psl", start, end, ref, alt, reads, doescount_mc)
                
            return qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, strand_ratio
            
    def edlib_read_count(self, reads, chr, start, end, ref, alt, ref_seq, alt_seq, doescount_mc=True, cvtN=True):

        refs    = []; alts    = []; others    = []
        refs_mc = []; alts_mc = []; others_mc = []
        strand_alt = [0, 0] #( +, - )
        for read in reads:
            qname = read.qname
            
            #####Fix:v0.3.0 SNVの場合はbase quality が低いものはNに(indelだと予期しない結果になるため注意)
            if cvtN and ref != '-' and alt != '-':
                tempSeq = self.cvtBadQualToN(read.seq, read.query_qualities, self.base_quality)
            else:
                tempSeq = read.seq
            
            # additionalEqualities makes slower
            # "in" is much faster than "additionalEqualities"
            if 'N' in tempSeq or 'N' in ref_seq:
                ref_nm = edlib.align(tempSeq, ref_seq, mode="HW",
                                    additionalEqualities=align_additionalEqualities)['editDistance']
            else:
                ref_nm = edlib.align(tempSeq, ref_seq, mode="HW")['editDistance']
                
            if 'N' in tempSeq or 'N' in alt_seq:
                alt_nm = edlib.align(tempSeq, alt_seq, mode="HW",
                                    additionalEqualities=align_additionalEqualities)['editDistance']
            else:
                alt_nm = edlib.align(tempSeq, alt_seq, mode="HW")['editDistance']
            
            if doescount_mc:
                if self.countmutationofread(start, end, ref, alt, read) >= self.mutation_cluster:
                    flag_mc = True
                else:
                    flag_mc = False
            
            if ref_nm < alt_nm:
                refs.append(qname)
            elif ref_nm > alt_nm:
                alts.append(qname)
                if read.is_reverse:
                    strand_alt[1] += 1
                else:
                    strand_alt[0] += 1
            else:
                others.append(qname)
                
            if doescount_mc and not flag_mc:
                if ref_nm < alt_nm:
                    refs_mc.append(qname)
                elif ref_nm > alt_nm:
                    alts_mc.append(qname)
                else:
                    others_mc.append(qname)
                                            
        if sum(strand_alt) != 0:
            strand_ratio = '{0:.3f}'.format(strand_alt[0] / float( strand_alt[0] + strand_alt[1] ))
        else:
            strand_ratio = '---'
            
        refs = set(refs); alts = set(alts); others = set(others)
        discordants = refs & alts
        refs -= discordants
        alts -= discordants
        others |= discordants
        others -= (refs | alts)
        
        if doescount_mc:
            refs_mc = set(refs_mc); alts_mc = set(alts_mc); others_mc = set(others_mc)
            discordants = refs_mc & alts_mc
            refs_mc -= discordants
            alts_mc -= discordants
            others_mc |= discordants
            others_mc -= (refs_mc | alts_mc)
    
            return list(refs), list(alts), list(others), list(refs_mc), list(alts_mc), list(others_mc), strand_ratio
        
        else:
            return list(refs), list(alts), list(others), strand_ratio
        
    ############################################################
    def ismutated(self, reads, chr, start, end, ref, alt):
        # start: 0-based
        
        ismut = [False] * len(reads)
        
        if ref != '-' and alt != '-': #SNV
            for k, read in enumerate(reads):
                pairs = read.get_aligned_pairs(matches_only=True)
                query_pos: list = [x[0] for x in pairs if x[1] == start]
                if len(query_pos) != 0 and read.seq[query_pos[0]] == alt:
                    ismut[k] = True

        elif ref == '-': #ins
            for k, read in enumerate(reads):
                pairs = read.get_aligned_pairs(matches_only=True)
                query_indices = [x[0] for x in pairs]
                query_pos: list = [x[0] for x in pairs if x[1] == start]
                
                if len(query_pos) != 0 and \
                    query_pos[0] < query_indices[-1] - len(alt) and \
                    all([query_pos[0] + 1 + s not in query_indices for s in range(len(alt))] ) and \
                    query_pos[0] + 1 + len(alt) in query_indices and \
                    read.seq[query_pos[0] + 1 : query_pos[0] + len(alt) + 1] == alt:
                        ismut[k] = True
                        
        else: #del
            for k, read in enumerate(reads):
                pairs = read.get_aligned_pairs(matches_only=True)
                ref_indices = [x[1] for x in pairs]
                pos_before = start - 1
                
                if pos_before in ref_indices and \
                    pos_before < ref_indices[-1] - len(ref) and \
                    all([pos_before + 1 + s not in ref_indices for s in range(len(ref))] ) and \
                    pos_before + 1 + len(ref) in ref_indices:
                        ismut[k] = True

        return ismut
    
    def applycruciformfilter(self, reads, qns_alt, genome_fa, chr, start, end, ref, alt):
        
        ismut = self.ismutated(reads, chr, start, end, ref, alt)
        reads_alt = [read for read, flag in zip(reads, ismut) if flag and read.is_proper_pair]
        
        invreads, noinvreads = self.cruciformcore.checkinv(
                            reads_alt, genome_fa, chr, start, end, ref, alt, self.cruciform_search_window)
        
        n_noinv = str(len(set([x.qname for x in noinvreads])))
        n_inv   = str(len(set([x.qname for x in invreads]) - 
                            set([x.qname for x in noinvreads])))
        
        if self.debug_mode:
            print('inverse reads: ', set([x.qname for x in invreads]))
            print('non-inverse reads: ', set([x.qname for x in noinvreads]))
                            
        return n_inv, n_noinv
    
    ############################################################
    def isindel(self, reads, reads_all_window, chr, start, end, ref, alt, qn_tumor_alt, output, genome_fa):
        if (ref == '-' or alt == '-') or len(qn_tumor_alt) == 0:
            return '---', '---'
        
        reads_all_window = [read for read in reads_all_window if read.mapping_quality >= self.mapping_quality ]
                                       
        # only use variant read
        reads_alt = [read for read in reads if read.qname in qn_tumor_alt]
        
        indels_nearby = isartifactbyindel.pickupindel(
                            chr, start, end, reads_all_window,self.search_length_indel, genome_fa)
        
        if len(indels_nearby) == 0 or len(reads_alt) == 0:
            return '---', '---'

        min_n_alt = 10000
        min_key = '---'
        
        for indeltype in ( '+', '-' ):
            if indeltype in indels_nearby:
                for key in indels_nearby[ indeltype ].keys():
                    
                    #indelpos is same as genomon output format (1-indexed)
                    indelpos = int(key.split( '\t' )[ 1 ])
                    bases = key.split( '\t' )[ 3 ]
                    if indeltype == '+': #insertion
                        indelref = '-'
                        indelalt = bases
                    else: #deletion
                        indelref = bases
                        indelalt = '-'
                        indelpos += 1
                    
                    seq_snv, seq_indel, seq_indelwithsnv = isartifactbyindel.makeEachReference(
                            chr, start, end, ref, alt, indelpos, indelref, indelalt, self.window, genome_fa )
                        
                    if self.realignment_algorithm == 'blat':
                        _, qnames_tumor_alt_indel1, _, _ = \
                            self.blat_read_count(reads_alt, chr, start, end, ref, alt, seq_indel, seq_snv, output, doescount_mc=False, cvtN=False)
                        if seq_indelwithsnv is not None:
                            _, qnames_tumor_alt_indel2, _, _ = \
                                self.blat_read_count(reads_alt, chr, start, end, ref, alt, seq_indel, seq_indelwithsnv, output, doescount_mc=False, cvtN=False)
                        else:
                            qnames_tumor_alt_indel2 = []
                            
                    elif self.realignment_algorithm == 'edlib':
                        _, qnames_tumor_alt_indel1, _, _ = \
                            self.edlib_read_count(reads_alt, chr, start, end, ref, alt, seq_indel, seq_snv, doescount_mc=False, cvtN=False)
                        if seq_indelwithsnv is not None:
                            _, qnames_tumor_alt_indel2, _, _ = \
                                self.edlib_read_count(reads_alt, chr, start, end, ref, alt, seq_indel, seq_indelwithsnv, doescount_mc=False, cvtN=False)
                        else:
                            qnames_tumor_alt_indel2 = []
                        
                    tumor_alt_indel = len(set(qnames_tumor_alt_indel1 + qnames_tumor_alt_indel2))
                        
                    if tumor_alt_indel < min_n_alt and tumor_alt_indel < len(set(qn_tumor_alt)):
                        min_n_alt = tumor_alt_indel
                        min_key = '{0}:{1}{2},{3}'.format(
                                        str(indelpos), indeltype, bases, indels_nearby[ indeltype ][ key ][0])
                        
        if min_key == '---':
            min_n_alt = '---'
        else:
            min_n_alt = str(min_n_alt)
            
        return min_n_alt, min_key
                        
                        
    ############################################################
    def calc_average_as_xs(self, aligner, reads, chr, start, end, ref, alt):
        ismut = self.ismutated(reads, chr, start, end, ref, alt)
        reads_alt = [read for read, flag in zip(reads, ismut) if flag and read.is_proper_pair]
        
        if all([read.has_tag("XS") & read.has_tag("AS") for read in reads_alt]):
            as_xs = [read.get_tag("AS") - read.get_tag("XS") for read in reads_alt]
            if len(as_xs) == 0: return '---'
            return f'{sum(as_xs) / len(as_xs):.1f}'
        
        else:
            as_xs = []
            
            for read in reads_alt:
                #use only primary alignment (this code remove secondary/supplementary alignment)
                alignments = [x for x in  aligner.align_seq(read.seq) if not x.flag & 256]
                
                if len(alignments) == 0: continue
                
                alignment = alignments[0]
                
                as_xs.append(alignment.AS - alignment.XS)
                
            if len(as_xs) == 0: return '---'
                
            return f'{sum(as_xs) / len(as_xs):.1f}'
    
    ############################################################
    def filter(self, in_tumor_bam, in_normal_bam, output, in_mutation_file):

        if in_tumor_bam and in_normal_bam:
            mode = 'pair'
        elif in_tumor_bam:
            mode = 'single'
        else:
            return
            
        srcfile = open(in_mutation_file,'r')
        hResult = open(output,'w')
        
        tumor_samfile = pysam.Samfile(in_tumor_bam, "rb")
        if mode == 'pair':
            normal_samfile = pysam.Samfile(in_normal_bam, "rb")
        genome_fa     = pysam.FastaFile(self.reference_genome)

        if self.calc_as_xs:
            aligner = BwaAligner(self.reference_genome)
        else:
            aligner = None
            
        if self.header_flag:
            self.write_header(mode, srcfile, hResult)
            
        for line in srcfile:
            line = line.rstrip()
            itemlist = line.split('\t')
            # annovar input file (not zero-based number)
            chr, start, end, ref, alt  = (itemlist[0], (int(itemlist[1]) - 1), int(itemlist[2]), itemlist[3], itemlist[4])
            
            if self.debug_mode:
                 print('{0}:{1}-{2}:{3}>{4}'.format(chr, start, end, ref, alt))
            
            tumor_ref = tumor_alt = tumor_other = normal_ref = normal_alt = normal_other = '---'
            tumor_ref_mc = tumor_alt_mc = tumor_other_mc = strand_ratio = '---'
            beta_01 = beta_mid = beta_09 = log10_fisher_pvalue = '---'
            n_repeat = min_n_alt_withindel = min_key_indel = normal_alt_all = '---'
            n_mapqual0 = rate_mapqual0 = '---'
            n_inv = n_noinv = '---'
            ave_as_xs = '---'
            
            ref_seq, alt_seq, ref_seq_onsite = self.getTwoReference(genome_fa, chr, start, end, ref, alt)
            
            n_repeat = self.isMicroSatellite(ref, alt, ref_seq_onsite)

            if tumor_samfile.count(chr,start,end) < self.max_depth:

                reads_all_window, reads_all = self.extractRead(tumor_samfile, chr, start, end, ref, alt)
                
                n_mapqual0, rate_mapqual0 = self.calc_mapq0(reads_all)
                
                reads = self.filterRead(reads_all)
                
                if len(reads) > 0:
                    
                    if not self.skip_realignment:
                        if self.realignment_algorithm == 'blat':
                            qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, \
                            qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc, strand_ratio = \
                                self.blat_read_count(reads, chr, start, end, ref, alt, ref_seq, alt_seq, output)
                        elif self.realignment_algorithm == 'edlib':
                            qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, \
                            qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc, strand_ratio = \
                                self.edlib_read_count(reads, chr, start, end, ref, alt, ref_seq, alt_seq)
                            
                        if self.debug_mode:
                            print('tumor-ref:', ','.join(qn_tumor_ref))
                            print('tumor-alt:', ','.join(qn_tumor_alt))
                            print('tumor-other:', ','.join(qn_tumor_other))
                                                
                        tumor_ref, tumor_alt, tumor_other, \
                        tumor_ref_mc, tumor_alt_mc, tumor_other_mc = \
                            [len(set(qn)) for qn in (qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, 
                                                    qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc)]
                                    
                        #! indelによるアーチファクトもカウントされなくなってしまうことに注意
                        if not self.only_realignment and len(reads_all_window) < self.max_depth*2: #x2に特に意味はない
                            min_n_alt_withindel, min_key_indel = self.isindel(
                                reads, reads_all_window, chr, start, end, ref, alt, qn_tumor_alt, output, genome_fa)
                            
                        if mode == 'single':
                            beta_01  = '{0:.3f}'.format(float(scipy.special.betaincinv( int(tumor_alt) + 1, int(tumor_ref) + 1, 0.1 )))
                            beta_mid = '{0:.3f}'.format(float( int(tumor_alt) + 1 ) / float( int(tumor_ref) + int(tumor_alt) + 2 ))
                            beta_09  = '{0:.3f}'.format(float(scipy.special.betaincinv( int(tumor_alt) + 1, int(tumor_ref) + 1, 0.9 )))

                    if not self.only_realignment:
                        if self.cruciform_filter:
                            n_inv, n_noinv = self.applycruciformfilter(reads, tumor_samfile, genome_fa, chr, start, end, ref, alt)
                            
                        if self.calc_as_xs:
                            ave_as_xs = self.calc_average_as_xs(aligner, reads, chr, start, end, ref, alt)
                        
                
            # normal bam analysis
            if mode == 'pair' and normal_samfile.count(chr,start,end) < self.max_depth:

                reads_all_window, reads_all = self.extractRead(normal_samfile, chr, start, end, ref, alt)
                
                n_mapqual0_normal, _ = self.calc_mapq0(reads_all)
                
                reads = self.filterRead(reads_all)
                
                if len(reads) > 0:
                    
                    if not self.skip_realignment:
                        if self.realignment_algorithm == 'blat':
                            qn_normal_ref,    qn_normal_alt,    qn_normal_other, _ = \
                                self.blat_read_count(reads, chr, start, end, ref, alt, ref_seq, alt_seq, output, doescount_mc=False)
                        elif self.realignment_algorithm == 'edlib':
                            qn_normal_ref,    qn_normal_alt,    qn_normal_other, _ = \
                                self.edlib_read_count(reads, chr, start, end, ref, alt, ref_seq, alt_seq, doescount_mc=False)

                        if self.debug_mode:
                            print('normal-ref:', ','.join(qn_normal_ref))
                            print('normal-alt:', ','.join(qn_normal_alt))
                        
                        normal_ref, normal_alt, normal_other = \
                            [len(set(qn)) for qn in (qn_normal_ref, qn_normal_alt, qn_normal_other)]
                            
                        if n_mapqual0_normal != '0':
                            reads_mapq0 = [read for read in reads_all if read.mapping_quality == 0]
                            
                            if (self.removedup_duplex or self.removedup_byumi) and len(reads_mapq0) > 0:
                                reads_mapq0 = self.removedupbyumi(reads_mapq0)
                                        
                            if self.realignment_algorithm == 'blat':
                                _, qn_normal_alt_map0, _, _ = self.blat_read_count(reads_mapq0, chr, start, end, ref, alt, ref_seq, alt_seq, output, doescount_mc=False)
                            elif self.realignment_algorithm == 'edlib':
                                _, qn_normal_alt_map0, _, _ = self.edlib_read_count(reads_mapq0, chr, start, end, ref, alt, ref_seq, alt_seq, doescount_mc=False)

                            normal_alt_all = len(set(qn_normal_alt_map0 + qn_normal_alt))
                        
            if mode == 'pair' and all([x != '---' for x in (tumor_ref, tumor_alt, normal_ref, normal_alt)]):
                _, fisher_pvalue = fisher((
                                           (int(tumor_ref),int(normal_ref)),
                                           (int(tumor_alt),int(normal_alt))
                                          ), alternative='two-sided')
                log10_fisher_pvalue = '{0:.3f}'.format(float(self.math_log_fisher_pvalue(fisher_pvalue)))

            if mode == 'pair':
                print((line +"\t"+ str(tumor_ref)  +"\t"+ str(tumor_alt)  +"\t"+ str(tumor_other)
                    +"\t"+ str(normal_ref) +"\t"+ str(normal_alt) +"\t"+ str(normal_other)
                    +"\t"+ ','.join((str(tumor_ref_mc), str(tumor_alt_mc), str(tumor_other_mc)))
                    +"\t"+ strand_ratio
                    +"\t"+ n_mapqual0 +"\t"+ rate_mapqual0 + '\t' + str(normal_alt_all)
                    +"\t"+ log10_fisher_pvalue
                    +"\t"+ n_repeat +"\t"+ min_n_alt_withindel +"\t"+ min_key_indel
                    +"\t"+ n_inv +"\t"+ n_noinv +"\t"+ ave_as_xs),
                    file=hResult) 
            else:
                print((line +"\t"+ str(tumor_ref)  +"\t"+ str(tumor_alt)  +"\t"+ str(tumor_other)
                    +"\t"+ ','.join((str(tumor_ref_mc), str(tumor_alt_mc), str(tumor_other_mc)))
                    +"\t"+ strand_ratio +"\t"+ n_mapqual0 +"\t"+ rate_mapqual0
                    +"\t"+ str(beta_01) +"\t"+ str(beta_mid) +"\t"+ str(beta_09)
                    +"\t"+ n_repeat +"\t"+ min_n_alt_withindel +"\t"+ min_key_indel
                    +"\t"+ n_inv +"\t"+ n_noinv +"\t"+ ave_as_xs),
                    file=hResult)
            
        ####
        tumor_samfile.close()
        if mode == 'pair':
            normal_samfile.close()
        genome_fa.close()
        
        if aligner is not None:
            del aligner

        hResult.close()
        srcfile.close()

        ####
        if not self.debug_mode:
            if os.path.exists(output + ".tmp.refalt.fa"):        os.unlink(output + ".tmp.refalt.fa")
            if os.path.exists(output + ".tmp.refalt.indel1.fa"): os.unlink(output + ".tmp.refalt.indel1.fa")
            if os.path.exists(output + ".tmp.refalt.indel2.fa"): os.unlink(output + ".tmp.refalt.indel2.fa")
            if os.path.exists(output + ".tmp.indel.fa"):         os.unlink(output + ".tmp.indel.fa")
            if os.path.exists(output + ".tmp.fa"):               os.unlink(output + ".tmp.fa")
            if os.path.exists(output + ".tmp.psl"):              os.unlink(output + ".tmp.psl")
            if os.path.exists(output + ".tmp.indel1.psl"):       os.unlink(output + ".tmp.indel1.psl")
            if os.path.exists(output + ".tmp.indel2.psl"):       os.unlink(output + ".tmp.indel2.psl")

