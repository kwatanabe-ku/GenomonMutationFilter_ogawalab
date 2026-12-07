# -*- coding: utf-8 -*-
import sys
import os
import re, copy
import pysam
import edlib
import logging
import subprocess
import shutil
import tempfile
import scipy.special
from scipy.stats import fisher_exact as fisher
import math
import isartifactbyindel
import cruciformfilter_core
from bwaaligner import BwaAligner

md_divide = re.compile('([0-9]+|[\^A-Z]+)')
align_additionalEqualities = [("N", "A"), ("N", "G"), ("N", "C"), ("N", "T")]

#####v0.4.2: read metrics (--read_metrics): 18 tumour columns after average_AS-XS (pair: suffix _tumor).
# mutil >= 0.6.3 keeps the same list in header_names.py: change both together.
READ_METRICS = ['MedianBQ_ref', 'MedianBQ_alt', 'MedianMAPQ_ref', 'MedianMAPQ_alt', 'MedianTLEN_ref', 'MedianTLEN_alt',
                'MedianInsertEndDist_alt', 'SDInsertEndDist_alt', 'MedianReadEndDist_alt', 'SDReadEndDist_alt',
                'MedianAlignEndDist_alt', 'SDAlignEndDist_alt', 'F1R2_ref', 'F1R2_alt', 'F2R1_ref', 'F2R1_alt',
                'NM_alt', 'ALF_alt']
cigar_divide = re.compile('([0-9]+)([MIDNSHP=X])')
CIGAR_OPS = {'M': 0, 'I': 1, 'D': 2, 'N': 3, 'S': 4, 'H': 5, 'P': 6, '=': 7, 'X': 8}


def _median(values):
    s = sorted(values)
    n = len(s)
    if n == 0:
        return None
    return float(s[n // 2]) if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


def _sd(values):
    # unbiased variance; fewer than 2 values give no value
    n = len(values)
    if n < 2:
        return None
    m = sum(values) / float(n)
    return math.sqrt(sum((x - m) ** 2 for x in values) / (n - 1))


def _mean(values):
    return sum(values) / float(len(values)) if len(values) > 0 else None


def _fmt(value, digits):
    return '---' if value is None else '{0:.{1}f}'.format(value, digits)


def _soft_clips(cigartuples):
    # (leading, trailing) soft-clip lengths; hard clips are skipped
    ops = list(cigartuples)
    i, j = 0, len(ops) - 1
    while i <= j and ops[i][0] == 5:
        i += 1
    while j >= i and ops[j][0] == 5:
        j -= 1
    lead = ops[i][1] if i <= j and ops[i][0] == 4 else 0
    trail = ops[j][1] if j > i and ops[j][0] == 4 else 0
    return lead, trail


def _psl_hit(fields):
    mismatches = int(fields[3])
    if int(fields[17]) > 1:
        sizes = fields[18].split(',')
        starts = fields[20].split(',')
        for i in range(1, int(fields[17])):
            mismatches += max(0, int(starts[i]) - int(starts[i - 1]) - int(sizes[i - 1]))
    return fields[13][-3:], int(fields[0]) - mismatches


def _read_allele(hits, score_difference):
    if len(hits) < 2:
        return None
    ref_scores = [-1000]
    alt_scores = [-1000]
    for allele, score in hits:
        if allele == 'ref':
            ref_scores.append(score)
        elif allele == 'alt':
            alt_scores.append(score)
    if len(hits) >= 3:
        ranked = sorted(ref_scores + alt_scores, reverse=True)
        if ranked[1] - ranked[2] <= score_difference:
            return None
    best_ref, best_alt = max(ref_scores), max(alt_scores)
    if best_ref == best_alt:
        return 'other' if best_ref != -1000 else None
    return 'alt' if best_alt > best_ref else 'ref'


def _fragment_allele(calls):
    if 'ref' in calls:
        return 'other' if 'alt' in calls else 'ref'
    if 'alt' in calls:
        return 'alt'
    return 'other' if calls else None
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
                debug_mode,
                read_metrics=False,
                tmp_dir=None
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
        self.read_metrics          =  read_metrics
        self.tmp_dir               =  tmp_dir
        # v0.4.2: bwa is loaded when a read lacking AS/XS is first met; realigned values are kept per read and dropped
        # once the variants have passed the read (as_xs_cache)
        self._aligner              =  None
        self.as_xs_cache           =  {}
        
        # v0.4.2 (2026/11/29): D, H and V added and unknown codes read as N, as in cruciformfilter_core
        self.complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N',
                            'M':'N', 'R':'N', 'Y':'N', 'W':'N', 'K':'N', 'S':'N', 'B':'N', 'D':'N', 'H':'N', 'V':'N'}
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

    #####Fix:v0.4.2: write_header was a staticmethod taking self and called print(hOUT=...), so --header always raised
    # a TypeError; with --read_metrics the 18 metric names follow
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
            
        if self.read_metrics:
            newheader += '\t' + '\t'.join([x + '_tumor' for x in READ_METRICS] if mode == 'pair' else READ_METRICS)
            
        header = hIN.readline().rstrip('\n')  
        print(header +"\t"+ newheader, file=hOUT)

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
        ref_start = max(0, start - self.window)
        ref_seq = genome_fa.fetch(chr, ref_start, end + self.window).upper()

        # The ANNOVAR insertion coordinate is the base before the insertion.
        allele_start = start - ref_start + (ref == '-')
        allele_end = end - ref_start
        replacement = '' if alt == '-' else alt
        alt_seq = ref_seq[:allele_start] + replacement + ref_seq[allele_end:]
        return ref_seq, alt_seq, ref_seq[allele_start:]

    def extractRead(self, bamfile, chr, start, end, ref, alt, window=None):
        # window: the fetch margin; the tumour needs search_length_indel for the nearby-indel check (isindel)
        if window is None:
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
        
    #####Fix:v0.4.2: the rule is chosen per read. Reads with ZA and ZB (markdup BAM) follow the markdup rule, reads with
    # RX only (consensus BAM) the consensus rule, reads without UMI tags are kept. Before, the first read decided: with
    # ZA and RX the markdup rule for all reads (none at a site where a read lacked ZA/ZB), otherwise nothing; the RX-only
    # branch was unreachable. A fragment is kept when any of its reads is kept, as before.
    def removedupbyumi(self, reads):
        if len(reads) == 0:
            return reads
        has_zab = lambda r: r.has_tag('ZA') and r.has_tag('ZB')
        reads_markdup   = [read for read in reads if has_zab(read)]
        reads_consensus = [read for read in reads if not has_zab(read) and read.has_tag('RX')]
        qnames_remain   = set(read.qname for read in reads if not has_zab(read) and not read.has_tag('RX'))
        if len(reads_markdup) > 0:
            qnames_remain |= self.removedup_markdup(reads_markdup)
        if len(reads_consensus) > 0:
            qnames_remain |= self.removedup_consensus(reads_consensus)
        return [read for read in reads if read.qname in qnames_remain]

    def removedup_markdup(self, reads):
        #####Fix:v0.3.0 20221114: UMIがあってremovedup_byumiがTrueの場合、①UMIが片方一致+そちら側の端が一致②反対側の端がTHRES_SHIFT以内　の場合、PCRerrorを伴ったduplicateとみなし、重複を削除する
        isF2R1 = lambda x: x.flag & 144 not in (0, 144)
        readsinfo = [{'start_insert': read.pos if read.is_forward else read.aend + read.tlen,
                    'end_insert'  : read.pos + read.tlen if read.is_forward else read.aend,
                    'qname'       : read.qname,
                    'meanQ'       : sum(read.query_qualities) / float(len(read.query_qualities)),
                    'umi1'        : read.get_tag('ZA') if not isF2R1(read) else read.get_tag('ZB'),
                    'umi2'        : read.get_tag('ZB') if not isF2R1(read) else read.get_tag('ZA')}
                    for read in reads]
                        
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
        # v0.4.2: a set (was a list searched once per read)
        return set(x['qname'] for x in readsinfo_rmdup)
            
    def removedup_consensus(self, reads):
        # removedup_byumiがTrueの場合、
        # UMI一致+端がTHRES_SHIFT以内
        #　の場合、PCRerrorを伴ったduplicateとみなし、重複を削除する
        readsinfo = []
        retained = set()
        for read in reads:
            tlen = read.template_length
            if (not tlen or not read.is_paired or read.mate_is_unmapped
                    or read.next_reference_id != read.reference_id):
                # An unknown template endpoint cannot establish a duplicate.
                retained.add(read.qname)
                continue
            if tlen > 0:
                start = read.reference_start
                end = start + tlen
            else:
                end = read.reference_end
                start = end + tlen
            qualities = read.query_qualities
            readsinfo.append({'start_insert': start, 'end_insert': end, 'qname': read.qname,
                              'meanQ': sum(qualities) / float(len(qualities)) if qualities else 0,
                              'umipair': read.get_tag('RX')})

        readsinfo = sorted(readsinfo, key=lambda x: (x['umipair'], x['start_insert'], x['end_insert']))

        # v0.4.2 (2026/12/01): each read is compared with every group of its RX whose representative start is within
        # removedup_thres (not only with the previous group), and a duplicate is within removedup_thres of the
        # representative's start and end; the representative is the read that opened the group, so the coordinates
        # do not drift along a chain. The read with the highest mean base quality of a group is kept, as before.
        THRES_SHIFT = self.removedup_thres
        isremain = [True] * len(readsinfo)
        groups = []         # open groups of the current RX: [start, end, kept index, its meanQ]
        umi = None
        for k, read in enumerate(readsinfo):
            if read['umipair'] != umi:
                umi = read['umipair']
                groups = []
            start, end = read['start_insert'], read['end_insert']
            # sorted by start: a group whose start is more than THRES_SHIFT before cannot match this or a later read
            groups = [g for g in groups if start - g[0] <= THRES_SHIFT]
            for g in groups:
                if abs(end - g[1]) <= THRES_SHIFT:
                    if read['meanQ'] > g[3]:
                        isremain[g[2]] = False
                        g[2], g[3] = k, read['meanQ']
                    else:
                        isremain[k] = False
                    break
            else:
                groups.append([start, end, k, read['meanQ']])

        readsinfo_rmdup = [x for x,y in zip(readsinfo, isremain) if y]
        return retained | {x['qname'] for x in readsinfo_rmdup}
        
    def writeRefAltSeq(self, ref_seq, alt_seq, label, output):
        with open(output, 'w') as hOUT:
            print(f'>{label}_ref', file=hOUT)
            print(ref_seq, file=hOUT)
            print(f'>{label}_alt', file=hOUT)
            print(alt_seq, file=hOUT)
        
    def blat_query_sequence(self, read, cvtN):
        sequence = read.seq
        # Mask low-quality bases for the usual alignment. Nearby-indel
        # rechecking passes cvtN=False, as before.
        if cvtN:
            sequence = self.cvtBadQualToN(sequence, read.query_qualities, self.base_quality)
        if self.realignment_algorithm == 'blat' and read.flag & 16:
            sequence = "".join(self.complement.get(base, 'N') for base in reversed(str(sequence)))
        return str(sequence)

    def write_reads(self, reads, output, cvtN, prefix):
        for read in reads:
            print('>' + prefix + self.add_readNo_to_qname(read), file=output)
            print(self.blat_query_sequence(read, cvtN), file=output)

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
    def summarize_blat_calls(self, calls, start, end, ref, alt, reads, doescount_mc, mate_calls=None):
        # calls: (name/mate, allele) of the first input record of each name/mate, whose metadata is used.
        # mate_calls: a dict to receive the calls (read metrics, cruciform filter and AS-XS of the tumour)
        if mate_calls is not None:
            calls = list(calls)
            mate_calls.update(calls)
        first_reads = {}
        for read in reads:
            first_reads.setdefault(self.add_readNo_to_qname(read), read)

        by_fragment = {}
        strand_alt = [0, 0]
        for mate, allele in calls:
            if allele is None:
                continue
            qname = mate[:-2]
            fragment = by_fragment.get(qname)
            if fragment is None:
                fragment = by_fragment[qname] = (set(), set())
            read = first_reads[mate]
            passes_mc = doescount_mc and self.countmutationofread(start, end, ref, alt, read) < self.mutation_cluster
            fragment[0].add(allele)
            if passes_mc:
                fragment[1].add(allele)
            if allele == 'alt':
                strand_alt[read.is_reverse] += 1

        counts = {'ref': [], 'alt': [], 'other': []}
        counts_mc = {'ref': [], 'alt': [], 'other': []}
        for qname, (alleles, clean_alleles) in by_fragment.items():
            allele = _fragment_allele(alleles)
            if allele is not None:
                counts[allele].append(qname)
            if doescount_mc:
                allele = _fragment_allele(clean_alleles)
                if allele is not None:
                    counts_mc[allele].append(qname)

        strand_ratio = '{0:.3f}'.format(strand_alt[0] / sum(strand_alt)) if sum(strand_alt) else '---'
        if doescount_mc:
            return (*counts.values(), *counts_mc.values(), strand_ratio)
        return (*counts.values(), strand_ratio)

    def unique_blat_mate_calls(self, reads, query_ids, query_calls):
        # v0.4.2 (2026/12/01): a name/mate that occurs more than once is decided by its first record only (the PSL
        # hits of all its records were pooled before)
        seen = set()
        for read, query_id in zip(reads, query_ids):
            mate = self.add_readNo_to_qname(read)
            if mate in seen:
                continue
            seen.add(mate)
            yield mate, query_calls.get(query_id)

    ############################################################
    def blat_read_count(self, reads, chr, start, end, ref, alt, ref_seq, alt_seq, output, doescount_mc=True, cvtN=True,
                        mate_calls=None):
        groups = [('', reads, doescount_mc)]
        calls = {'': mate_calls} if mate_calls is not None else None
        return self.blat_unique_groups(groups, chr, start, end, ref, alt, ref_seq, alt_seq, output, cvtN, calls)['']

    #####v0.4.2 (2026/12/01): also with --debug (the FASTA and PSL of the last BLAT call stay next to the output);
    # the per-call PSL summary of --debug (summarizeRefAlt) is removed
    def blat_unique_groups(self, groups, chr, start, end, ref, alt, ref_seq, alt_seq, output, cvtN=True, mate_calls=None):
        """Align independent read groups (tag, reads, count_mc) against the same reference and alternate sequence,
        each distinct query sequence once. mate_calls: {tag: dict} to receive the per-mate calls of these groups."""
        sequence_ids = {}
        group_query_ids = []
        for _, reads, _ in groups:
            query_ids = []
            for read in reads:
                sequence = self.blat_query_sequence(read, cvtN)
                query_id = sequence_ids.get(sequence)
                if query_id is None:
                    query_id = sequence_ids[sequence] = len(sequence_ids)
                query_ids.append(query_id)
            group_query_ids.append(query_ids)

        label = ','.join(str(x) for x in (chr, start, end, ref, alt))
        refs, query, psl = (output + suffix for suffix in ('.tmp.refalt.fa', '.tmp.fa', '.tmp.unique.psl'))
        self.writeRefAltSeq(ref_seq, alt_seq, label, refs)
        with open(query, 'w') as fasta:
            for sequence, query_id in sequence_ids.items():
                fasta.write(f'>q{query_id}\n{sequence}\n')
        del sequence_ids

        with open(os.devnull, 'w') as null:
            subprocess.check_call(self.blat_cmds + [refs, query, psl], stdout=null, stderr=subprocess.STDOUT)

        scores = {}
        with open(psl) as handle:
            for line in handle:
                fields = line.rstrip('\n').split('\t')
                if fields[0].isdigit():
                    query_id = int(fields[9][1:])
                    scores.setdefault(query_id, []).append(_psl_hit(fields))
        query_calls = {index: _read_allele(hits, self.score_difference) for index, hits in scores.items()}
        del scores

        results = {}
        for (tag, reads, count_mc), query_ids in zip(groups, group_query_ids):
            calls = self.unique_blat_mate_calls(reads, query_ids, query_calls)
            results[tag] = self.summarize_blat_calls(calls, start, end, ref, alt, reads, count_mc,
                                                     mate_calls.get(tag) if mate_calls else None)
        return results
            
    def edlib_read_count(self, reads, chr, start, end, ref, alt, ref_seq, alt_seq, doescount_mc=True, cvtN=True,
                         mate_calls=None):
        # mate_calls: a dict to receive the call of the first record of each name/mate (v0.4.2 2026/12/01)

        refs    = []; alts    = []; others    = []
        refs_mc = []; alts_mc = []; others_mc = []
        strand_alt = [0, 0] #( +, - )
        seen = set()
        for read in reads:
            mate = self.add_readNo_to_qname(read)
            if mate in seen:
                continue
            seen.add(mate)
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
            if mate_calls is not None:
                mate_calls.setdefault(self.add_readNo_to_qname(read),
                                      'ref' if ref_nm < alt_nm else 'alt' if ref_nm > alt_nm else 'other')
                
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
        # v0.4.2 (2026/11/29): indels test membership on sets (were list scans); the same reads are alt
        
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
                query_pos: list = [x[0] for x in pairs if x[1] == start]
                if len(query_pos) == 0: continue
                query_indices = set(x[0] for x in pairs)
                
                if query_pos[0] < pairs[-1][0] - len(alt) and \
                    all([query_pos[0] + 1 + s not in query_indices for s in range(len(alt))] ) and \
                    query_pos[0] + 1 + len(alt) in query_indices and \
                    read.seq[query_pos[0] + 1 : query_pos[0] + len(alt) + 1] == alt:
                        ismut[k] = True
                        
        else: #del
            for k, read in enumerate(reads):
                pairs = read.get_aligned_pairs(matches_only=True)
                ref_indices = set(x[1] for x in pairs)
                pos_before = start - 1
                
                if pos_before in ref_indices and \
                    pos_before < pairs[-1][1] - len(ref) and \
                    all([pos_before + 1 + s not in ref_indices for s in range(len(ref))] ) and \
                    pos_before + 1 + len(ref) in ref_indices:
                        ismut[k] = True

        return ismut
    
    def applycruciformfilter(self, reads, qns_alt, genome_fa, chr, start, end, ref, alt, reads_alt=None):
        
        #####Fix:v0.4.2: every alt read that passed the MAPQ, flag and UMI filters (proper pairs only before)
        # reads_alt (v0.4.2 2026/12/01): the alt reads of the realignment calls with the variant aligned (filter_sites)
        if reads_alt is None:
            ismut = self.ismutated(reads, chr, start, end, ref, alt)
            reads_alt = [read for read, flag in zip(reads, ismut) if flag]
        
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
        qn_alt_set = set(qn_tumor_alt)
        reads_alt = [read for read in reads if read.qname in qn_alt_set]
        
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
    #####Fix:v0.4.2: every alt read (proper pairs only before; 2026/12/01: alt as called by the realignment, see
    # filter_sites, with the variant aligned or not). The source is chosen per read: the
    # AS and XS tags when the read has both, else bwa mem realignment of that read only (before, one read without tags
    # sent every alt read of the site to bwa). bwa is loaded at the first read that needs it (get_aligner), and a
    # realigned read is not realigned again for a nearby variant (as_xs_cache).
    def calc_average_as_xs(self, reads, chr, start, end, ref, alt, reads_alt=None):
        if reads_alt is None:
            ismut = self.ismutated(reads, chr, start, end, ref, alt)
            reads_alt = [read for read, flag in zip(reads, ismut) if flag]
        
        as_xs = []
        for read in reads_alt:
            if read.has_tag("AS") and read.has_tag("XS"):
                as_xs.append(read.get_tag("AS") - read.get_tag("XS"))
                continue
            key = (read.query_name, read.is_read1)
            hit = self.as_xs_cache.get(key)
            if hit is None:
                #use only primary alignment (this code remove secondary/supplementary alignment)
                alignments = [x for x in self.get_aligner().align_seq(read.seq) if not x.flag & 256]
                value = alignments[0].AS - alignments[0].XS if len(alignments) > 0 else None
                hit = (value, chr, read.reference_end)
                self.as_xs_cache[key] = hit
            if hit[0] is not None:
                as_xs.append(hit[0])
                
        if len(as_xs) == 0: return '---'
        return f'{sum(as_xs) / len(as_xs):.1f}'

    def get_aligner(self):
        if self._aligner is None:
            self._aligner = BwaAligner(self.reference_genome)
        return self._aligner

    def evict_as_xs_cache(self, chr, start):
        # variants come sorted by position: reads that end before this variant are not needed again
        self.as_xs_cache = {k: v for k, v in self.as_xs_cache.items() if v[1] == chr and v[2] > start}

    ############################################################
    # v0.4.2: read metrics (--read_metrics); definitions in the plan, section 3.4
    def classify_ref_alt(self, read, start, end, ref, alt):
        """('alt' | 'ref' | None, query index of the variant base, its reference position); indels use the base
        before the event. Used with --skip_realign (realigned_classes otherwise); alt is decided as in ismutated, ref
        is its counterpart."""
        pairs = read.get_aligned_pairs(matches_only=True)
        if ref != '-' and alt != '-': #SNV
            query_pos = [x[0] for x in pairs if x[1] == start]
            if len(query_pos) == 0: return None, None, None
            base = read.seq[query_pos[0]]
            if base == alt: return 'alt', query_pos[0], start
            if base == ref: return 'ref', query_pos[0], start
            return None, None, None

        elif ref == '-': #ins
            query_indices = [x[0] for x in pairs]
            query_set = set(query_indices)
            query_pos = [x[0] for x in pairs if x[1] == start]
            if len(query_pos) == 0: return None, None, None
            q0 = query_pos[0]
            if q0 < query_indices[-1] - len(alt) and \
                all([q0 + 1 + s not in query_set for s in range(len(alt))]) and \
                q0 + 1 + len(alt) in query_set and \
                read.seq[q0 + 1 : q0 + len(alt) + 1] == alt:
                return 'alt', q0, start
            if (q0 + 1, start + 1) in set(pairs):
                return 'ref', q0, start
            return None, None, None

        else: #del
            ref_indices = [x[1] for x in pairs]
            ref_set = set(ref_indices)
            pos_before = start - 1
            query_pos = [x[0] for x in pairs if x[1] == pos_before]
            if len(query_pos) == 0: return None, None, None
            if pos_before < ref_indices[-1] - len(ref) and \
                all([pos_before + 1 + s not in ref_set for s in range(len(ref))]) and \
                pos_before + 1 + len(ref) in ref_set:
                return 'alt', query_pos[0], pos_before
            pair_set = set(pairs)
            if all([(query_pos[0] + j, pos_before + j) in pair_set for j in range(len(ref) + 2)]):
                return 'ref', query_pos[0], pos_before
            return None, None, None

    @staticmethod
    def insert_end_distance(read, vpos):
        """Distance from vpos to the nearer insert end (5' ends of the forward and the reverse read, soft clips
        included; the mate end from its position and the MC tag), or None for reads without a usable mate."""
        if not read.is_paired or read.mate_is_unmapped or read.next_reference_id != read.reference_id or \
            read.is_reverse == read.mate_is_reverse or not read.has_tag('MC'):
            return None
        mate_cigar = [(CIGAR_OPS[op], int(n)) for n, op in cigar_divide.findall(read.get_tag('MC'))]
        if len(mate_cigar) == 0: return None
        mate_lead, mate_trail = _soft_clips(mate_cigar)
        mate_reflen = sum(n for op, n in mate_cigar if op in (0, 2, 3, 7, 8))
        lead, trail = _soft_clips(read.cigartuples)
        if not read.is_reverse:
            fwd5 = read.reference_start - lead
            rev5 = read.next_reference_start + mate_reflen - 1 + mate_trail
        else:
            rev5 = read.reference_end - 1 + trail
            fwd5 = read.next_reference_start - mate_lead
        if not fwd5 <= vpos <= rev5: return None
        return min(vpos - fwd5, rev5 - vpos)

    @staticmethod
    def orientation_counts(reads_info):
        """(F1R2, F2R1) fragments; a fragment counts once when its reads agree (read 1 forward or read 2 reverse: F1R2).
        Unpaired reads have no orientation and are skipped (v0.4.2 2026/11/29; they were counted as F2R1)."""
        frag = {}
        for read, q, vpos in reads_info:
            if not read.is_paired:
                continue
            o = 'F1R2' if (read.is_read1 and not read.is_reverse) or (read.is_read2 and read.is_reverse) else 'F2R1'
            frag.setdefault(read.query_name, set()).add(o)
        return (sum(1 for s in frag.values() if s == {'F1R2'}), sum(1 for s in frag.values() if s == {'F2R1'}))

    def classify_reads(self, reads, start, end, ref, alt):
        """classify_ref_alt of every read, in read order (one scan of the aligned pairs per read and site)."""
        return [self.classify_ref_alt(read, start, end, ref, alt) for read in reads]

    @staticmethod
    def query_index_at(read, rpos):
        """The query index (soft clips counted) of the base aligned to the reference position rpos, or None when rpos
        is not aligned in the read (outside it, deleted, skipped)."""
        r = read.reference_start
        if rpos < r or rpos >= read.reference_end:
            return None
        q = 0
        for op, n in read.cigartuples:
            if op in (0, 7, 8):
                if rpos < r + n:
                    return q + rpos - r
                q += n
                r += n
            elif op in (1, 4):
                q += n
            elif op in (2, 3):
                if rpos < r + n:
                    return None
                r += n
        return None

    def realigned_classes(self, reads, calls, start, ref, alt):
        """(kind, query index, reference position) per read as classify_ref_alt, with kind ('ref', 'alt' or None) from
        the realignment call of the read's name/mate. The position is the variant (SNV), the base before the inserted
        bases (insertion) or before the deleted bases (deletion); the query index is None when it is not aligned."""
        vpos = start - 1 if alt == '-' else start
        seen = set()
        classes = []
        for read in reads:
            mate = self.add_readNo_to_qname(read)
            if mate in seen:
                classes.append((None, None, None))
                continue
            seen.add(mate)
            kind = calls.get(mate)
            if kind not in ('ref', 'alt'):
                classes.append((None, None, None))
                continue
            classes.append((kind, self.query_index_at(read, vpos), vpos))
        return classes

    def read_metrics_values(self, reads, chr, start, end, ref, alt, classes=None):
        """The 18 READ_METRICS values for the reads counted at the site (after the MAPQ, flag and UMI filters).
        classes: classify_reads(reads, ...) when already computed."""
        if classes is None:
            classes = self.classify_reads(reads, start, end, ref, alt)
        classified = []
        kinds = {}
        for read, (kind, q, vpos) in zip(reads, classes):
            if kind is None: continue
            classified.append((read, kind, q, vpos))
            kinds.setdefault(read.query_name, set()).add(kind)
        # a fragment with both ref and alt reads is left out of every column
        alt_reads = [(r, q, v) for r, k, q, v in classified if k == 'alt' and kinds[r.query_name] == {'alt'}]
        ref_reads = [(r, q, v) for r, k, q, v in classified if k == 'ref' and kinds[r.query_name] == {'ref'}]

        # the base quality and the read/alignment end distances need the variant aligned in the read (q not None)
        bq   = lambda rs: [r.query_qualities[q] for r, q, v in rs if q is not None and r.query_qualities is not None]
        mapq = lambda rs: [r.mapping_quality for r, q, v in rs]
        tlen = lambda rs: [abs(r.template_length) for r, q, v in rs]
        insert_d = [d for d in (self.insert_end_distance(r, v) for r, q, v in alt_reads) if d is not None]
        read_d   = [min(q, len(r.query_sequence) - 1 - q) for r, q, v in alt_reads if q is not None]
        align_d  = [min(q - r.query_alignment_start, r.query_alignment_end - 1 - q) for r, q, v in alt_reads if q is not None]
        f1r2_ref, f2r1_ref = self.orientation_counts(ref_reads)
        f1r2_alt, f2r1_alt = self.orientation_counts(alt_reads)
        nm  = [self.countmutationofread(start, end, ref, alt, r) for r, q, v in alt_reads if r.has_tag('MD')]
        alf = [r.get_tag('AS') / float(len(r.query_sequence)) for r, q, v in alt_reads if r.has_tag('AS')]

        return [_fmt(_median(bq(ref_reads)), 1), _fmt(_median(bq(alt_reads)), 1),
                _fmt(_median(mapq(ref_reads)), 1), _fmt(_median(mapq(alt_reads)), 1),
                _fmt(_median(tlen(ref_reads)), 1), _fmt(_median(tlen(alt_reads)), 1),
                _fmt(_median(insert_d), 1), _fmt(_sd(insert_d), 1),
                _fmt(_median(read_d), 1), _fmt(_sd(read_d), 1),
                _fmt(_median(align_d), 1), _fmt(_sd(align_d), 1),
                str(f1r2_ref), str(f1r2_alt), str(f2r1_ref), str(f2r1_alt),
                _fmt(_mean(nm), 2), _fmt(_median(alf), 3)]
    
    ############################################################
    def filter(self, in_tumor_bam, in_normal_bam, output, in_mutation_file):

        if in_tumor_bam and in_normal_bam:
            mode = 'pair'
        elif in_tumor_bam:
            mode = 'single'
        else:
            return
            
        #####Fix:v0.4.2: blat files go to a directory of this process under --tmp_dir (default $TMPDIR, else the system
        # temporary directory) instead of next to the output on the shared filesystem; --debug keeps the old place
        if self.debug_mode:
            tmpdir = None
            work = output
        else:
            tmpdir = tempfile.mkdtemp(prefix='mutfilter_realignment_', dir=self.tmp_dir)
            work = os.path.join(tmpdir, 'blat')
        try:
            # v0.4.2 (2026/11/29): the result is written in the output directory and moved into place when complete,
            # so a failed run leaves no partial output and an existing output unchanged
            parent = os.path.dirname(os.path.abspath(output))
            with tempfile.TemporaryDirectory(prefix='.mutfilter_realignment.', dir=parent) as staging:
                result = os.path.join(staging, 'result')
                self.filter_sites(in_tumor_bam, in_normal_bam, result, in_mutation_file, mode, work)
                os.replace(result, output)
        finally:
            if tmpdir is not None:
                shutil.rmtree(tmpdir, ignore_errors=True)
            self._aligner = None
            self.as_xs_cache = {}

    def normal_read_groups(self, bam, chr, start, end, ref, alt):
        if bam.count(chr, start, end) >= self.max_depth:
            return [], None

        # v0.4.2 (2026/11/29): only the reads within 3 bases of the variant are used for the normal (the nearby-indel
        # check runs on the tumour), so the fetch margin is min(3, search_length_indel) instead of search_length_indel;
        # the same reads are selected
        _, reads = self.extractRead(bam, chr, start, end, ref, alt, window=min(3, self.search_length_indel))
        normal = self.filterRead(reads)
        low_mapq = [read for read in reads if read.mapping_quality < self.mapping_quality]
        if not low_mapq:
            return normal, None
        if self.removedup_duplex or self.removedup_byumi:
            low_mapq = self.removedupbyumi(low_mapq)
        return normal, low_mapq

    def filter_sites(self, in_tumor_bam, in_normal_bam, output, in_mutation_file, mode, work):
            
        srcfile = open(in_mutation_file,'r')
        hResult = open(output,'w')
        
        #####Fix:v0.4.2: CRAM is decoded with --ref_genome, not with the reference named in the UR: tag of its header
        tumor_samfile = pysam.Samfile(in_tumor_bam, "rb", reference_filename=self.reference_genome)
        normal_samfile = None
        if mode == 'pair':
            normal_samfile = pysam.Samfile(in_normal_bam, "rb", reference_filename=self.reference_genome)
        genome_fa     = pysam.FastaFile(self.reference_genome)

        #####Fix:v0.4.2: no bwa index here; get_aligner loads it at the first read without the AS/XS tags
            
        if self.header_flag:
            self.write_header(mode, srcfile, hResult)

        paired_realign = mode == 'pair' and not self.skip_realignment
        use_blat = self.realignment_algorithm == 'blat'
        # the tumour, normal and low-MAPQ normal reads of a candidate in one BLAT call (also with --debug)
        batch_blat = paired_realign and use_blat
        count_reads = self.blat_read_count if use_blat else self.edlib_read_count
            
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
            metrics = ['---'] * len(READ_METRICS)
            
            ref_seq, alt_seq, ref_seq_onsite = self.getTwoReference(genome_fa, chr, start, end, ref, alt)
            
            n_repeat = self.isMicroSatellite(ref, alt, ref_seq_onsite)

            if self.calc_as_xs and len(self.as_xs_cache) > 0:
                self.evict_as_xs_cache(chr, start)

            reads = []
            reads_all_window = []
            within_max_depth = tumor_samfile.count(chr, start, end) < self.max_depth
            if within_max_depth:
                reads_all_window, reads_all = self.extractRead(tumor_samfile, chr, start, end, ref, alt)
                n_mapqual0, rate_mapqual0 = self.calc_mapq0(reads_all)
                reads = self.filterRead(reads_all)
                del reads_all

            count_args = (chr, start, end, ref, alt, ref_seq, alt_seq)
            if use_blat:
                count_args += (work,)
            # v0.4.2 (2026/12/01): the realignment call of each tumour name/mate (BLAT or edlib), from which the read
            # metrics, the cruciform filter and AS-XS take ref and alt
            tumour_calls = {}
            merged = {}
            if batch_blat:
                normal_reads, low_mapq_reads = self.normal_read_groups(normal_samfile, chr, start, end, ref, alt)
                groups = [('T', reads, True), ('N', normal_reads, False), ('L', low_mapq_reads, False)]
                groups = [group for group in groups if group[1]]
                if len(groups) > 1:
                    merged = self.blat_unique_groups(groups, *count_args, mate_calls={'T': tumour_calls})

            def count_group(tag, group_reads, doescount_mc=True, mate_calls=None):
                if tag in merged:
                    return merged[tag]
                return count_reads(group_reads, *count_args, doescount_mc=doescount_mc, mate_calls=mate_calls)

            if reads:
                if not self.skip_realignment:
                    qn_tumor_ref,    qn_tumor_alt,    qn_tumor_other, \
                    qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc, strand_ratio = \
                        count_group('T', reads, mate_calls=tumour_calls)

                    if self.debug_mode:
                        print('tumor-ref:', ','.join(qn_tumor_ref))
                        print('tumor-alt:', ','.join(qn_tumor_alt))
                        print('tumor-other:', ','.join(qn_tumor_other))

                    tumor_ref, tumor_alt, tumor_other, \
                    tumor_ref_mc, tumor_alt_mc, tumor_other_mc = \
                        [len(set(qn)) for qn in (qn_tumor_ref, qn_tumor_alt, qn_tumor_other,
                                                qn_tumor_ref_mc, qn_tumor_alt_mc, qn_tumor_other_mc)]

                    #! indelによるアーチファクトもカウントされなくなってしまうことに注意
                    if not self.only_realignment and len(reads_all_window) < self.max_depth*2: #x2に特に意味はない
                        min_n_alt_withindel, min_key_indel = self.isindel(
                            reads, reads_all_window, chr, start, end, ref, alt, qn_tumor_alt, work, genome_fa)

                    if mode == 'single':
                        beta_01  = '{0:.3f}'.format(float(scipy.special.betaincinv( int(tumor_alt) + 1, int(tumor_ref) + 1, 0.1 )))
                        beta_mid = '{0:.3f}'.format(float( int(tumor_alt) + 1 ) / float( int(tumor_ref) + int(tumor_alt) + 2 ))
                        beta_09  = '{0:.3f}'.format(float(scipy.special.betaincinv( int(tumor_alt) + 1, int(tumor_ref) + 1, 0.9 )))

                # v0.4.2 (2026/12/01): ref and alt of every tumour read are the realignment calls of its name/mate
                # (the first record of a name/mate decides); with --skip_realign, the bases aligned at the variant
                # (classify_ref_alt). Reads whose variant position is not aligned (soft clip, deletion) are left out of
                # the cruciform filter and of the position-dependent metrics. The read metrics leave out fragments with
                # both ref and alt reads; the cruciform filter and AS-XS use every alt read.
                alt_needed = not self.only_realignment and (self.cruciform_filter or self.calc_as_xs)
                if self.read_metrics or alt_needed:
                    if self.skip_realignment:
                        classes = self.classify_reads(reads, start, end, ref, alt)
                    else:
                        classes = self.realigned_classes(reads, tumour_calls, start, ref, alt)
                    if self.read_metrics:
                        metrics = self.read_metrics_values(reads, chr, start, end, ref, alt, classes=classes)

                if alt_needed:
                    if self.cruciform_filter:
                        reads_alt = [read for read, c in zip(reads, classes) if c[0] == 'alt' and c[1] is not None]
                        n_inv, n_noinv = self.applycruciformfilter(reads, None, genome_fa, chr, start, end, ref, alt,
                                                                   reads_alt=reads_alt)

                    if self.calc_as_xs:
                        reads_alt = [read for read, c in zip(reads, classes) if c[0] == 'alt']
                        ave_as_xs = self.calc_average_as_xs(reads, chr, start, end, ref, alt, reads_alt=reads_alt)
            elif within_max_depth and self.read_metrics:
                metrics = self.read_metrics_values(reads, chr, start, end, ref, alt, classes=[])

            # Count low-MAPQ support independently of whether any normal read
            # passed the MAPQ threshold for the regular realignment counts.
            if paired_realign:
                if not batch_blat:
                    normal_reads, low_mapq_reads = self.normal_read_groups(normal_samfile, chr, start, end, ref, alt)
                qn_normal_alt = []
                if normal_reads:
                    qn_normal_ref, qn_normal_alt, qn_normal_other, _ = count_group(
                        'N', normal_reads, doescount_mc=False)
                    if self.debug_mode:
                        print('normal-ref:', ','.join(qn_normal_ref))
                        print('normal-alt:', ','.join(qn_normal_alt))
                    normal_ref, normal_alt, normal_other = [
                        len(set(qn)) for qn in (qn_normal_ref, qn_normal_alt, qn_normal_other)]

                if low_mapq_reads is not None:
                    _, lowmapq_alt, _, _ = count_group('L', low_mapq_reads, doescount_mc=False)
                    normal_alt_all = len(set(lowmapq_alt + qn_normal_alt))

            if mode == 'pair' and all([x != '---' for x in (tumor_ref, tumor_alt, normal_ref, normal_alt)]):
                _, fisher_pvalue = fisher((
                                           (int(tumor_ref),int(normal_ref)),
                                           (int(tumor_alt),int(normal_alt))
                                          ), alternative='two-sided')
                log10_fisher_pvalue = '{0:.3f}'.format(float(self.math_log_fisher_pvalue(fisher_pvalue)))

            metrics_text = ('\t' + '\t'.join(metrics)) if self.read_metrics else ''

            if mode == 'pair':
                print((line +"\t"+ str(tumor_ref)  +"\t"+ str(tumor_alt)  +"\t"+ str(tumor_other)
                    +"\t"+ str(normal_ref) +"\t"+ str(normal_alt) +"\t"+ str(normal_other)
                    +"\t"+ ','.join((str(tumor_ref_mc), str(tumor_alt_mc), str(tumor_other_mc)))
                    +"\t"+ strand_ratio
                    +"\t"+ n_mapqual0 +"\t"+ rate_mapqual0 + '\t' + str(normal_alt_all)
                    +"\t"+ log10_fisher_pvalue
                    +"\t"+ n_repeat +"\t"+ min_n_alt_withindel +"\t"+ min_key_indel
                    +"\t"+ n_inv +"\t"+ n_noinv +"\t"+ ave_as_xs + metrics_text),
                    file=hResult) 
            else:
                print((line +"\t"+ str(tumor_ref)  +"\t"+ str(tumor_alt)  +"\t"+ str(tumor_other)
                    +"\t"+ ','.join((str(tumor_ref_mc), str(tumor_alt_mc), str(tumor_other_mc)))
                    +"\t"+ strand_ratio +"\t"+ n_mapqual0 +"\t"+ rate_mapqual0
                    +"\t"+ str(beta_01) +"\t"+ str(beta_mid) +"\t"+ str(beta_09)
                    +"\t"+ n_repeat +"\t"+ min_n_alt_withindel +"\t"+ min_key_indel
                    +"\t"+ n_inv +"\t"+ n_noinv +"\t"+ ave_as_xs + metrics_text),
                    file=hResult)
            
        ####
        tumor_samfile.close()
        if mode == 'pair':
            normal_samfile.close()
        genome_fa.close()

        hResult.close()
        srcfile.close()
