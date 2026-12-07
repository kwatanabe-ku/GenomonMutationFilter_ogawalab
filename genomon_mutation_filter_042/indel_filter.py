import os
import re
import pysam
import argparse
import logging
import subprocess
import tempfile
import auto_vivification as autov


PILEUP_MARKS = re.compile(r'\^.|\$|([+-])([0-9]+)')


def parse_read_bases(read_bases):
    """(bases without the read start/end marks and the indels, [(type, declared bases)]) of an mpileup read-base
    column. v0.4.2 (2026/11/29): read left to right with the declared indel lengths, so a '^' mark skips its
    mapping-quality character (also '+', '-' or a digit), lengths of any number of digits and inserted bases with
    '*'/'#' pads or any IUPAC code are read whole (a regular expression on A/C/G/T/N/R/M before).
    v0.4.2 (2026/12/01): the marks are found with one regular expression instead of character by character (the
    same result)."""
    if '+' not in read_bases and '-' not in read_bases:
        if '^' not in read_bases and '$' not in read_bases:
            return read_bases, []
        return PILEUP_MARKS.sub('', read_bases), []
    kept = []
    indels = []
    cursor = 0
    while True:
        m = PILEUP_MARKS.search(read_bases, cursor)
        if m is None:
            kept.append(read_bases[cursor:])
            break
        kept.append(read_bases[cursor:m.start()])
        cursor = m.end()
        if m.group(1):
            num = int(m.group(2))
            indels.append((m.group(1), read_bases[cursor:cursor + num]))
            cursor += num
    return ''.join(kept), indels

#
# Class definitions
#
class Indel_filter:

    ############################################################
    def __init__(self, search_length, min_depth, min_mismatch, af_thres, neighbor, header_flag, samtools_path, samtools_params):
        self.search_length = search_length
        self.min_depth = min_depth
        self.min_mismatch = min_mismatch
        self.af_thres = af_thres
        self.neighbor = neighbor
        self.header_flag = header_flag
        self.samtools_path = samtools_path
        self.samtools_params = samtools_params
   
 
    ############################################################
    def filter_main(self, chr, start, end, ref, alt, in_bam):

        region = chr +":"+str(max(0, (start - self.search_length + 1))) +"-"+ str(end + self.search_length)

        cmd_list = [self.samtools_path,'mpileup']
        cmd_list.extend(self.samtools_params.split(" "))
        cmd_list.extend(['-r', region, in_bam])
        
        with tempfile.TemporaryFile() as stderr:
            with subprocess.Popen(cmd_list, stdout=subprocess.PIPE, stderr=stderr, text=True) as pileup:
                try:
                    result = self.count_pileup(pileup.stdout, start, end)
                except BaseException:
                    pileup.terminate()
                    raise
                status = pileup.wait()
                if status:
                    stderr.seek(0, os.SEEK_END)
                    stderr.seek(max(0, stderr.tell() - 8192))
                    raise RuntimeError(f'samtools mpileup failed for {in_bam} at {region} (exit {status}): '
                                       + stderr.read().decode(errors='replace').strip())
                return result

    def count_pileup(self, lines, start, end):
        max_mismatch_count = 0
        max_mismatch_rate = 0
        for mpileup in lines:
            mp_list = mpileup.rstrip('\n').split('\t')
            mp_list_len = len( mp_list )
            coordinate = mp_list[ 0:3 ]

            #
            # skip if depth is 0
            #
            if mp_list[ 3 ] == '0' or ( mp_list_len > 6 and mp_list[ 6 ] == '0' ):
                continue
                
            #
            # skip if depth < min_depth
            #
            if int(mp_list[ 3 ]) < self.min_depth:
                continue

            #
            depth = mp_list[ 3 ]
            read_bases = mp_list[ 4 ]
            qual_list = mp_list[ 5 ]

            #
            # position id,
            # mpileup output 4th row(number of read covering the site),
            # 5th row(read bases),
            # 6th row(base quality)
            #
            indel = autov.auto_vivification()

            #
            # Look for deletion/insertion and save info in 'indel' dictionary
            # (type: + or -, bases: the declared number of inserted/deleted bases), removing them,
            # '^' with its mapping quality and '$' from the read bases
            #
            read_bases, indels_at_site = parse_read_bases( read_bases )
            for type, bases in indels_at_site:
                if bases.islower():
                    strand = ( '-', '+' )
                else:
                    strand = ( '+', '-' )

                # '#' is the reverse-strand form of the '*' pad
                key = '\t'.join( coordinate + [ bases.upper().replace( '#', '*' ) ] )
                if type in indel and key in indel[ type ]:
                    indel[ type ][ key ][ strand[ 0 ] ] += 1
                else:
                    indel[ type ][ key ][ strand[ 0 ] ] = 1
                    indel[ type ][ key ][ strand[ 1 ] ] = 0

            #
            # Error check
            #
            if len( read_bases ) != len( qual_list ):
                logging.error( "mpileup data is not good: {0}, {1}".format( mpileup, read_bases ) )
                exit(1)

            #
            for type in ( '+', '-' ):
                if type in indel:
                    for key in indel[ type ].keys():
                        start_pos = mp_list[ 1 ]
                           
                        mismatch_count = ( indel[ type ][ key ][ '-' ] + indel[ type ][ key ][ '+' ])
                        mismatch_rate = (float(mismatch_count) / float(depth))

                        if mismatch_rate >= max_mismatch_rate:
                            start_pos = int(start_pos)
                            end_pos   = int(start_pos)

                            if (type == '-'):
                                start_pos = int(start_pos) + 1
                                end_pos = int(start_pos) + len((key.split('\t'))[3]) - 1 

                            if ((start_pos - self.neighbor <= int(start) + 1 and int(start) + 1 <= self.neighbor + end_pos) 
                              or(start_pos - self.neighbor <= int(end)      and  int(end)       <= self.neighbor + end_pos)): 

                                max_mismatch_count = mismatch_count
                                max_mismatch_rate  = mismatch_rate
                                
        return (max_mismatch_count, max_mismatch_rate)


    ############################################################
    def filter_main_anno(self, in_mutation_file, in_bam, output, thread_idx, is_multi_thread):

        with open(in_mutation_file, 'r') as srcfile, open(output, 'w' if is_multi_thread else 'a') as result:
            if self.header_flag and thread_idx == 1:
                srcfile.readline()

            for line in srcfile:
                line = line.rstrip()
                items = line.split('\t')
                # ANNOVAR coordinates are 1-based.
                chr, start, end, ref, alt = items[0], int(items[1]) - 1, int(items[2]), items[3], items[4]
                count, rate = self.filter_main(chr, start, end, ref, alt, in_bam)
                if count <= self.min_mismatch or rate <= self.af_thres:
                    print(f'{line}\t{count}\t{rate:.3f}', file=result)


    ############################################################
    def Print_header(self, in_mutation_file, hResult):
        with open(in_mutation_file,'r') as srcfile:
            header = srcfile.readline().rstrip('\n')  
            newheader = ("indel_mismatch_count\tindel_mismatch_rate")
            print(header +"\t"+ newheader, file=hResult)
            

    ############################################################
    def filter(self, in_mutation_file, in_bam, output):
    
        parent = os.path.dirname(os.path.abspath(output))
        with tempfile.TemporaryDirectory(prefix='.mutfilter_indel.', dir=parent) as tmp:
            result = os.path.join(tmp, 'result')
            with open(result, 'w') as handle:
                if self.header_flag:
                    self.Print_header(in_mutation_file, handle)
            self.filter_main_anno(in_mutation_file, in_bam, result, 1, False)
            os.replace(result, output)
