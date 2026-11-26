#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Mar 17 09:28:28 2022

@author: mikaylafernholz
Comments on call_polyA_sites.py

call_polyA_sites.py - Use Quant-seq read2s to locate polyA sites
====================================================

:Author: Ian Sudbery, Charlotte Vandermeulen, Mikayla Fernholz
:Release: $Id$
:Date: |today|
:Tags: Python

Purpose
-------

Based on 3P-seq analysis described here:
http://bartellab.wi.mit.edu/protocols/3PSeqV2.pdf

Usage
-----

python call_polyA_sites.py BAMFILE [OPTIONS]


Type::

   python cgat_script_template.py --help

for command line help.

Command line options
--------------------
"""
#import necessary modules
from email.policy import default
import sys
import cgatcore.experiment as E
import cgat.Bed as Bed
import os
import pysam

import iCLIP

def find_peaks_in_contig(getter,
                         contig,
                         strand,
                         rpm,
                         window_width=12,
                         threshold_height=1,
                         threshold_sum=2,
                         dtype="int32"):
    '''This function performs the main algo. It scans the specified contig
    finding the maximum point, records its position and signal, and then
    groups it with the `width` bases either side, and removes them from the
    signal. It returns a list of "peaks", each a list with the  with the
    following fields:

    0: contig
    1: start (0-based)
    2: end (half-open)
    3: norm_peak_height
    4: norm sum of signal in peak
    5: strand
    6: location of highest peak'''
    

    results = list()#empty list for peak info
    contig0 = getter(contig, strand=strand, dtype=dtype)
    contig_sum = contig0.sum()
    last_index = contig0.last_valid_index()

    while contig_sum > 0:
        peak_location = contig0.idxmax() #returns peak with max count
        #E.debug(print(peak_location))
        peak_start = peak_location - window_width#lower bound of peak window
        peak_end = peak_location + window_width + 1#upper bound of peak window
        peak = contig0.loc[peak_start:peak_end]#window of nearby peaks
        peak_height = contig0.loc[peak_location]#count of max reads at peak pos
        peak_sum = peak.sum()#add smaller peaks to peak sum
        norm_peak_height = peak_height/rpm
        norm_peak_sum = peak_sum/rpm
        contig0[peak_start:peak_end] = 0#set smaller peaks to 0 after adding to sum
        contig_sum = contig_sum - peak_sum#removes thos peaks from total peak sum

        if (peak_start < 0):
            peak_start = 0#sets -ve peak window to start of scaffold
        if (peak_end > last_index):
            E.debug(peak_end)
            peak_end = last_index + 1#sets max peak window to end of scaffold
            E.debug(peak_end)

        #if peak height or sum less than some thresholds restart control at top
        #of while loop
        if (norm_peak_height <= threshold_height) or (
            peak_sum <= threshold_sum): 
            continue

        results.append([contig, int(peak_start), int(peak_end),
                       round(norm_peak_height,3), round(norm_peak_sum,3), strand])
            #add main peak, start pos, end pos, norm peak height, norm peak
            #sum, and strand
            
    return (results)

def output_peak_to_bed(outfile, peak):
    '''Takes a peak line as output by find_peaks_in_contig and
    converts to bed format and outputs to the provided file'''

    outbed = Bed.Bed()#this is a cgat thing
    outbed.contig = peak[0]#contig name is first column
    outbed.start = peak[1]#start pos is second column
    outbed.end = peak[2]#end pos in third column
    outbed["name"] = peak[3]#norm peak height is 4th column
    outbed["score"] = peak[4]#norm peak total sum is 5th column
    outbed["strand"] = peak[5]#strand peak is on is 6th column
    
    outfile.write(str(outbed) + "\n")#write above info to new line

    
def main(argv=None):
    """script main.
    parses command line options in sys.argv, unless *argv* is given.
    """

    if argv is None:
        argv = sys.argv

    profiles = list(iCLIP.getters.profiles.keys())

    # setup command line parser
    parser = E.OptionParser(version="%prog version: $Id$",
                            usage=globals()["__doc__"])

    parser.add_option("-H", "--peak-height", dest="peak_height", type="int",
                      default=1,
                      help="Minimum normalized peak height to call a peak")
    parser.add_option("--peak-sum", dest="peak_sum", type="int",
                      default=2,
                      help="Minimum norm sum of reads in window to call peak")
    parser.add_option("-w", "--peak-width", dest="peak_width", type="int",
                      default=12,
                      help="Number of bases to include either side of highest"
                           "point in peak")

    # add common options (-h/--help, ...) and parse command line
    (options, args) = E.start(parser, argv=argv)

    
    bamfile = pysam.AlignmentFile(args[0])#read in bamfile from command line
    rpm = int(pysam.view("-c", "-F 0x4", args[0]))/1000000
    
    #settings for how to treat the reads
    polyA_signal = iCLIP.make_getter(bamfile=bamfile,
                                use_deletions=False,
                                 offset=0,
                                 filter_end="read1")

    contigs = bamfile.references#gets the contigs as a list

    out_peaks = list()
    
    #find peaks on a contig by contig basis and in a sense-dependent manner
    for contig in contigs:
        results_plus = find_peaks_in_contig(polyA_signal, contig, "+", rpm,
                                       window_width=options.peak_width,
                                       threshold_height=options.peak_height,
                                       threshold_sum=options.peak_sum)
        results_minus = find_peaks_in_contig(polyA_signal, contig, "-", rpm,
                                       window_width=options.peak_width,
                                       threshold_height=options.peak_height,
                                       threshold_sum=options.peak_sum)
        #add peaks to the results list
        out_peaks.extend(results_plus)
        out_peaks.extend(results_minus)
        #E.debug(
        #    "Done with contig %s, found %i peaks" %
        #    (contig, len(results_plus + results_minus)))

    #E.debug("Starting output....")

    #for each peak convert the information to bed format
    for peak in out_peaks:
        output_peak_to_bed(options.stdout, peak)

    E.stop()

if __name__ == "__main__":
    sys.exit(main(sys.argv))
