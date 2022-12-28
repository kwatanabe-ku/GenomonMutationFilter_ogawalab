# -*- coding: utf-8 -*-
import os, copy
import re
import pysam
import subprocess
from auto_vivification import auto_vivification
from operator import itemgetter

target = re.compile( '([\+\-])([0-9]+)([ACGTNacgtn]+)' )
remove_chr = re.compile( '\^.' )

min_indel = 2

############################################################
# It is difficult to use pileup to detect indels in this version of pysam,
# because PileupColumn does not have "get_query_sequences" or "get_query_names",
# and it is complicated to detect indel bases.
def pickupindel(chr, start, end, ref, alt, in_bam, search_length, samtools_path, samtools_params, reference_genome):
    max_mismatch_count = 0
    max_mismatch_rate = 0
    
    region = chr +":"+str(max(0, (start - search_length + 1))) +"-"+ str(end + search_length)

    cmd_list = [samtools_path,'mpileup','--output-QNAME','-x','-f',reference_genome]
    cmd_list.extend(samtools_params.split(" "))
    cmd_list.extend(['-r', region, in_bam])
        
    FNULL = open(os.devnull, 'w')
    
    indel = auto_vivification()

    pileup = subprocess.Popen(cmd_list, stdout=subprocess.PIPE, stderr = FNULL)
    end_of_pipe = pileup.stdout
    for mpileup in end_of_pipe:
    
        mp_list = str( mpileup.translate( None, '\n' ) ).split( '\t' )
        mp_list_len = len( mp_list )
        coordinate = mp_list[ 0:3 ]

        if mp_list[ 3 ] == '0':
            continue
            
        if mp_list[ 4 ].count('+') + mp_list[ 4 ].count('-') < min_indel:
            continue
        
        depth       = mp_list[ 3 ]
        read_bases  = mp_list[ 4 ]
        qual_list   = mp_list[ 5 ]
        qnames      = mp_list[ 6 ]
        qname_list  = qnames.split(',')
        
        read_bases = remove_chr.sub( '', read_bases )
        read_bases = read_bases.translate( None, '$' ) 

        deleted = 0
        iter = target.finditer( read_bases )
        for m in iter:
            site = m.start()
            indeltype = m.group( 1 )
            num = m.group( 2 )
            bases = m.group( 3 )[ 0:int( num ) ]
            k_base_before = site - deleted - 1
            baseqname = qname_list[ k_base_before ]
    
            key = '\t'.join( coordinate + [ bases.upper() ] )
            if indeltype in indel and key in indel[ indeltype ]:
                indel[ indeltype ][ key ].append(baseqname)
            else:
                indel[ indeltype ][ key ] = [baseqname]
    
            read_bases = read_bases[ 0:site - deleted ] + read_bases[ site + int(num) + len( num ) + 1 - deleted: ]
            deleted += 1 + len( num ) + int( num )


    for indeltype in ( '+', '-' ):
        if indeltype in indel:
            for key in indel[ indeltype ].keys():
                indel[ indeltype ][ key ] = len(set(indel[ indeltype ][ key ]))
                
            for key in indel[ indeltype ].keys():
                if indel[ indeltype ][ key ] < min_indel:
                    del indel[ indeltype ][ key ]
                
    FNULL.close()
    
    return indel # index is the base before indel
    
############################################################
def makeseq(refseq, starts, refs, alts, start_original, window):

    #sort 1.start 2.insertion is before SNV and deletion
    #in python, sort is stable.
    starts, refs, alts = zip(*sorted(
                                sorted(zip(starts, refs, alts), key=itemgetter(1), reverse=True),
                                key=itemgetter(0)
                            ))

    muttypes = []
    for ref, alt in zip(refs, alts):
        if ref == '-':   muttype = 'insertion'
        elif alt == '-': muttype = 'deletion'
        else:            muttype = 'SNV'
        
        muttypes.append(muttype)

    thresbypattern = {('SNV', 'insertion'):0,
                      ('SNV', 'deletion'):1,
                      ('SNV', 'SNV'):1,
                      ('deletion', 'insertion'):1,
                      ('deletion', 'deletion'):2,
                      ('deletion', 'SNV'):1,
                      ('insertion', 'insertion'):1,
                      ('insertion', 'deletion'):2,
                      ('insertion', 'SNV'):1}
        
    seq = copy.copy(refseq)
    shift = window-start_original
    #shift: 2つ以上変異を組み込むと、先にindelが入った場合に場所がずれていくので、そこを修正するため
    
    for n, (start, ref, alt, muttype) in enumerate(zip(starts, refs, alts, muttypes)):
        #同じサンプルで併存がみられるものだけをループのたびにpath_bamに残していく
        #併存がどれもみられなくなったら結合をやめてNoneを返す
        if n != 0:
            diff = start - ( starts[n-1] + len(refs[n-1]) - 1 )
            muttypepair = (muttypes[n-1], muttype)
            if diff < thresbypattern[muttypepair]:
                return None
            
        #start is 0-based
        end = start + len(ref)
            
        if muttype == 'SNV':
            seq = seq[:start+shift] + alt + seq[end+shift:] 
            shift += len(alt) - len(ref)
            
        elif muttype == 'deletion':
            seq = seq[:start+shift] + seq[end+shift:]
            shift -= len(ref)
            
        elif muttype == 'insertion':
            seq = seq[:start+shift+1] + alt + seq[end+shift:]
            shift += len(alt)
            
    return seq

############################################################
def makeEachReference(chr, start, end, ref, alt, indelpos, indelref, indelalt, output1, output2, window, reference_genome):
    
    ref_seq = ""
    label = ','.join([chr, str(start), str(end), ref, alt])
    range = chr + ":" + str(int(start) - window + 1) +"-"+ str(int(end) + window)
    for item in pysam.faidx(reference_genome, range):
        if item[0] == ">": continue
        ref_seq = ref_seq + item.rstrip('\n').upper()
        ref_seq = ref_seq.replace('>', '')
        ref_seq = ref_seq.replace(range, '')
        
    indelpos -= 1 #0-based
        
    seq_indelwithsnv = makeseq(ref_seq, [start, indelpos], [ref, indelref], [alt, indelalt], start, window)
    seq_indel = makeseq(ref_seq, [indelpos], [indelref], [indelalt], start, window)
    seq_snv = makeseq(ref_seq, [start], [ref], [alt], start, window)
    # seq = ref_seq
    # shift = (indelpos + 1) - (start + 1)
    
    # # for insertion
    # if indelref == "-":
        # seq = seq[0:(window + shift + 1)] + indelalt + seq[window + shift + 1:]
    # # for deletion
    # elif indelalt == "-":
        # seq = seq[0:(window + shift)] + seq[window + shift + len(indelref):]

    hOUT = open(output1, 'w')    
    
    print >> hOUT, '>' + label + "_alt"
    print >> hOUT, seq_snv
    print >> hOUT, '>' + label + "_ref"
    print >> hOUT, seq_indel
    
    hOUT.close()
    
    if seq_indelwithsnv is not None:
        
        hOUT = open(output2, 'w')    
        
        print >> hOUT, '>' + label + "_alt"
        print >> hOUT, seq_indelwithsnv
        print >> hOUT, '>' + label + "_ref"
        print >> hOUT, seq_indel
    
        hOUT.close()
    
    else:
        if os.path.isfile(output2):
            os.remove(output2)
    
    
    # # for insertion
    # if ref == "-":
        # seq     = seq[0:(window + 1)] + alt + seq[-window:]
    # # for deletion
    # elif alt == "-":
        # seq     = seq[0:window] + seq[-window:]
     # # for SNV
    # else:
        # seq     = seq[0:window] + alt + seq[-window:]

    
    
    
    

                            