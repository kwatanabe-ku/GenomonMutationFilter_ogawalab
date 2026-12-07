# -*- coding: utf-8 -*-

import sys
import os
import math
import argparse
import logging
# v0.4.2 (2026/11/29): each filter is imported by its subcommand, so indel, breakpoint and simplerepeat do not load
# scipy, edlib, rapidfuzz or bwa


#
# Main
#
#####v0.4.2: options of realignment that are accepted but not used
UNUSED_REALIGNMENT_OPTIONS = {'-m': 'v0.3.1', '--tumor_min_mismatch': 'v0.3.1', '-M': 'v0.3.1',
                              '--normal_max_mismatch': 'v0.3.1', '--samtools_path': 'v0.3.2',
                              '--samtools_params': 'v0.3.2'}


def warn_unused_options(argv):
    for token in argv:
        name = token.split('=', 1)[0]
        if name in UNUSED_REALIGNMENT_OPTIONS:
            print('mutfilter realignment: warning: %s is not used since %s and has no effect' %
                  (name, UNUSED_REALIGNMENT_OPTIONS[name]), file=sys.stderr)


def run_realignment_filter(arg):
    from realignment_filter import realignment_filter

    warn_unused_options(sys.argv[2:])
    logging.info( 'realignment filter start')
    #####Fix:v0.3.0 20221114: removedup_byumi, removedup_thresを追加
    #####Fix:v0.3.2 20230104: debugを追加
    realignf = realignment_filter(
                    arg.ref_genome,
                    arg.tumor_min_mismatch,
                    arg.normal_max_mismatch,
                    arg.window_size,
                    arg.score_difference,
                    arg.blat_path,
                    arg.header_flag,
                    arg.max_depth,
                    arg.exclude_sam_flags,
                    arg.mapping_quality,
                    arg.base_quality,
                    arg.mutation_cluster,
                    arg.removedup_byumi,
                    arg.removedup_duplex,
                    arg.removedup_thres,
                    arg.cruciform_filter,
                    arg.cruciform_search_window,
                    arg.cruciform_min_matchrate,
                    arg.calc_as_xs,
                    arg.search_length_indel,
                    arg.realign_algo,
                    arg.skip_realign,
                    arg.only_realign,
                    arg.debug,
                    read_metrics = arg.read_metrics,
                    tmp_dir = arg.tmp_dir
                )
    realignf.filter(arg.bam1, arg.bam2, arg.output, arg.target_mutation_file)
    logging.info( 'realignment filter end')


def run_indel_filter(arg):
    from indel_filter import Indel_filter

    logging.info( 'indel filter start')
    indelf = Indel_filter(
                    arg.search_length,
                    arg.min_depth,
                    arg.min_mismatch,
                    arg.af_thres,
                    arg.neighbor,
                    arg.header_flag,
                    arg.samtools_path,
                    arg.samtools_params
                )
    indelf.filter(arg.target_mutation_file, arg.bam2, arg.output)
    logging.info( 'indel filter end')


def run_breakpoint_filter(arg):
    from breakpoint_filter import Breakpoint_filter

    logging.info( 'breakpoint filter start')
    bpf = Breakpoint_filter(
                    arg.max_depth,
                    arg.min_clip_size,
                    arg.junc_num_thres,
                    arg.mapq_thres,
                    arg.header_flag,
                    arg.exclude_sam_flags
                )
    bpf.filter(arg.target_mutation_file, arg.bam2, arg.output)
    logging.info( 'breakpoint filter end')


def run_simple_repeat_filter(arg):
    from simple_repeat_filter import Simple_repeat_filter

    logging.info( 'simple repeat filter start')
    simplef = Simple_repeat_filter(
                    arg.simple_repeat_db,
                    arg.header_flag
                )
    simplef.filter(arg.target_mutation_file, arg.output)
    logging.info( 'simple repeat filter end')
