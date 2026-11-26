'''
motifContentFromSequence.py - template for cgat scripts
====================================================

:Author:
:Tags: Python

Purpose
-------

From a fastq file containing sequencing results for synthetic UTRs library building,
determine motifs content in the sUTRs, deduplicate reads and counts reads per sUTR.

Outputs:
    - [PREFIX]_failed.tsv
    List of reads failing UTR profiling, contains read name and log of fail
    Failed sequencing:
        1. The two RE cutting sites are back to back (directly connected)
        2. The RE cut sites are present (likely empty vector).
        3. The sequence upstream of the insert was not detected.
        4. The sequence downstream of the insert was not detected.
        6. Ambiguity in linker of motif sequence during profiling.
    - [PREFIX]_sUTR_counts.tsv
    - [PREFIX]_stats.txt


Allowing user-defined mismatches in linker/motif sequence.

Usage
-----

.. Example use case

Example::

   python motifContentFromSequence.py -i input.fastq(.gz) -o /path/to/out/directory

Type::

   python motifContentFromSequence.py --help

for command line help.

Command line options
--------------------

"-i", "--input-fasta": Fastq file of sequencing, with IDs
"-l", "--linker-sequence":Table of lowstab motifs to remove from highstab
"-1", "--RE1-site": Sequence of Restriction Enzyme 1 cut site
"-2", "--RE2-site": Sequence of Restriction Enzyme 1 cut site
"-o", "--output-directory: path to directory where outputs are written
"-p", "--output-prefix": Output prefix
"-u", "--upstream-sequence: Excepected sequence upstream of insert
"-d", "--downstream-sequence: Excepected sequence downstream of insert
"-m", "--list-motifs": List of motifs expected in insert
"-s", "--mismatch": Number of allowed mismatches, default is 1


'''
import sys
import cgatcore.experiment as E
import cgatcore.iotools as iotools
from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
import regex
from umi_tools import UMIClusterer
import os
import random
from umi_tools._dedup_umi import edit_distance
from collections import defaultdict

def main(argv=None):
    """script main.
    parses command line options in sys.argv, unless *argv* is given.
    """

    if argv is None:
        argv = sys.argv

    # setup command line parser
    parser = E.OptionParser(version="%prog version: $1.0$",
                            usage=globals()["__doc__"])

    parser.add_option("-i", "--input-fasta", dest="fastq", type=str,
                        help="Fasta files of sequencing, with IDs")
    parser.add_option("-l", "--linker-sequence", dest="linker", type=str,
                        help="Table of lowstab motifs to remove from highstab")
    parser.add_option("-1", "--RE1-site", dest="RE1site", type=str,
                        help="Sequence of Restriction Enzyme 1 cut site")
    parser.add_option("-2", "--RE2-site", dest="RE2site", type=str,
                        help="Sequence of Restriction Enzyme 1 cut site")
    parser.add_option("-o", "--output-directory", dest="out_dir", type=str,
                        help="Full path directory where outputs are written")
    parser.add_option("-p", "--output-prefix", dest="out_pre", type=str,
                        help="Output prefix")
    parser.add_option("-u", "--upstream-sequence", dest="upstream", type=str,
                        help="Excepected sequence upstream of insert")
    parser.add_option("-d", "--downstream-sequence", dest="downstream", type=str,
                            help="Excepected sequence downstream of insert")
    parser.add_option("-m", "--list-motifs", dest="motifs", type=str,
                        help="List of motifs expected in insert")
    parser.add_option("-s", "--motif_mismatch", dest="mis_motif", type=int,
                        help="Number of allowed mismatches in motifs, default is 1")
    parser.add_option("-n", "--linker_mismatch", dest="mis_linker", type=int,
                        help="Number of allowed mismatches in linker, default is 0")
            

    parser.set_defaults(
        motifs="/data/highstab_Ts.list",
        linker="TCTAGC",
        RE1site="TCTAGA",
        RE2site="GCTAGC",
        out_dir="./",
        out_pre="out",
        upstream="AAACGGCCGGCC", 
        downstream="CCTGCAGGCGGGG",
        mis_motif = 1,
        mis_linker = 0
    )

    # add common options (-h/--help, ...) and parse command line
    (options, args) = E.start(parser, argv=argv)


    linker = options.linker #sequence linker
    rev_linker = str(Seq(linker).reverse_complement())
    #List of possible motifs
    motifs = open(options.motifs).readlines()
    motifs = [s.strip() for s in motifs]
    #Sorting it so it checks for matches with longer motifs first (less ambiguity)
    motifs = sorted(motifs, key=len, reverse = True)
    before = (options.upstream)
    after = (options.downstream)
    siteRE1 = (options.RE1site)
    siteRE2 = (options.RE2site)
    mis_motif = options.mis_motif
    mis_linker = options.mis_linker
    motif_dict = defaultdict(list)

    for m in motifs:
        motif_dict[len(m)].append(m.encode())

    #E.debug(("MOTIF DICT", motif_dict))

    max_motif_length = max(motif_dict.keys())
    min_motif_length = min(motif_dict.keys())


    def check_motifs(sequence, motif_dict, min_l, max_l, linker, mis_motif, mis_linker):
        '''returns the best matched motif, along with the position of the end
        of the motif'''
        #Get a sequence sandwich linker-any seq of possible motif length-linker 
        pattern = "(?:%s){s<=%i}(?P<motif>.{%i,%i})(?:%s){s<=%i}" % (
            linker, mis_linker, min_l, max_l, linker, mis_linker)
        m_obj = regex.match(pattern, sequence)

        if m_obj is None:
            return (sequence[:6]+".."+sequence[-6:], 0, "Linker Fail")

        motif_seq = m_obj.groups("motif")[0]
        motif_pos = m_obj.span("motif")
        motif_len = len(motif_seq)

        b_dist = motif_len
        b_seq = [""]

        #Get motifs with same length sandwiched between linkers
        query_motifs = motif_dict[motif_len]
        if len(query_motifs) == 0:
            #E.debug("Empty motif dict for %i bases motif is %s" % (motif_len, motif_seq))
            fake = 0
        for target_motif in motif_dict[motif_len]:
            #Calculate edit distance for each motifs of that length
            hamming = edit_distance(target_motif, motif_seq.encode())

            if hamming == 0:
                #Perfect match is returned
                return (motif_seq, motif_pos[1], "Success")

            elif hamming==b_dist:
                #Worst match (edit distance == length motif)
                b_seq.append(target_motif.decode())

            elif hamming < b_dist:
                #Change b_edit to edit distance(s) of matche(s)
                b_dist = hamming
                #Get sequence(s) of matched motif(s)
                b_seq = [target_motif.decode()]

        if b_dist <= mis_motif and len(b_seq) == 1:
            return (b_seq[0], motif_pos[1], "Success")
        elif b_dist <= mis_motif and len(b_seq) > 1:
            return (b_seq, motif_pos[1], "Multiple Matches Fail")
        else:
            return (b_seq[0], 0, "Motif Fail")

    #Checking linker and motifs ambiguity
    linker_ambiguity = []
    for m in motifs:
        matched = regex.search("(%s){s<=1}" % (linker), m)
        if matched is None:
            continue
        else:
            linker_ambiguity.append(m)
    #Checking motifs-motifs ambiguity
    motifs_ambiguity = []
    for m in motifs:
        for m2 in motifs:
            matched = regex.search("(%s){s<=1}" % (m2), m)
            if matched is None:
                continue
            else:
                motifs_ambiguity.append([m,m2])

    ###Motifs Content###
    SUTRs_content_ID_SUTR = []
    SUTRs_content_UMI_SUTR = []
    SUTRs_content_length = []
    SUTRs_content_NumberOfMotifs = []
    SUTRs_content_MotifsOrder = []
    SUTRs_content_seq = []

    SUTRs_failed_ID_SUTR = []
    SUTR_failed_problem = []

    SUTR_fastq =  SeqIO.parse(iotools.open_file(options.fastq), "fastq")


    #Loop through sequences
    n = 0
    ambiguous = 0
    several = 0
    for sequence in SUTR_fastq:
        n += 1
        #E.debug("Processing read %i" % n)
        #Get sutr id and extract UMI
        seq_id = sequence.id
        umi_id = seq_id.split("_")[1]
        #Get sequence
        seq = str(sequence.seq)

       #Detect empty vector -- this should likely only be in the failed reads fastq
            # This can be back to back RE sites
            # RE sites separated by a small number of bases (undigested vector)
            # A single hybrid site, indicating vector re-annealed to itself
        if regex.search("(%s%s){s<=1}(%s){e<=2}" % (siteRE1,siteRE2,after), seq) is not None or\
            regex.search("^(%s)$"% (linker), seq) is not None or\
            regex.search("(%s).{1,10}(%s)(%s){e<=2}" % (siteRE1,siteRE2,after), seq) is not None or\
            regex.search("^(%s)(%s){e<=2}$" % (linker, after), seq) is not None: 
            #empty
            SUTRs_failed_ID_SUTR.append(seq_id)
            SUTR_failed_problem.append("Empty vector")
            continue
          
        #Detect if SUTR is completely flipped
            #Starts with RE1 and ends with RE2, contains reversed linker sequences
        if regex.search("^(%s){s<=%i}.{%i,%i}(%s)(.+)(%s){s<=%i}(%s){e<=2}" %(siteRE1,mis_linker,min_motif_length,max_motif_length,rev_linker,siteRE2,mis_linker,after), seq) is not None:
            SUTRs_failed_ID_SUTR.append(seq_id)
            SUTR_failed_problem.append("Fully reversed SUTR")
            continue
          
        #Detect if SUTR contains reverse motifs
            #Has RE1 followed by rev linker
            #Has RE1 followed by RE2
            #Has RE2 followed by linker
        if seq.count(rev_linker) >= 3 or \
	        regex.match("(%s).{%i,%i}(%s)" % (siteRE1,min_motif_length,max_motif_length,rev_linker), seq) is not None or\
            regex.search("(%s).{%i,%i}(%s)"%(siteRE1,min_motif_length,max_motif_length,siteRE2),seq) is not None or\
            regex.search("(%s){s<=%i}.{%i,%i}(%s){s<=%i}(%s){e<=2}"%(siteRE2,mis_linker,min_motif_length,max_motif_length,linker,mis_linker,after),seq) is not None:
            SUTRs_failed_ID_SUTR.append(seq_id)
            SUTR_failed_problem.append("RE sites present: wrong direction insertion")
            continue

        #Get sequence from 1st linker to last linker
        iterator = list(regex.finditer("(?b)(?:%s){s<=%i}(%s){e<=2}" % (linker, mis_linker, after), seq))

        if len(iterator) != 0:
            *_, end = iterator

            start_span = 0
            #End point of end sequences' best match
            end_span = end.span()[0] + len(linker)
            check_ending_length = seq[end_span:]
            seq = seq[start_span:end_span]
            if seq == linker or len(check_ending_length) > 50:
                SUTRs_failed_ID_SUTR.append(seq_id)
                SUTR_failed_problem.append("Linker + downstream at start/middle of sequence")
                continue

        else:
            SUTRs_failed_ID_SUTR.append(seq_id)
            SUTR_failed_problem.append("Didn't detect sequence downstream of insert")
            linker_match = regex.search("(?b)(.{6})(%s){e<=2}" % after, seq)
            
        #Now loop in that sequence
        matched_motifs_seq = []
        number_motifs = 0
        length_utr = len(seq)
        cached_seq = seq
        while seq is not None:

            #Check if last linker
            if len(seq) == len(linker):
                SUTRs_content_length.append(length_utr)
                SUTRs_content_ID_SUTR.append(seq_id)
                SUTRs_content_UMI_SUTR.append(umi_id)
                SUTRs_content_NumberOfMotifs.append(number_motifs)
                SUTRs_content_MotifsOrder.append(matched_motifs_seq)
                #add sequence to table
                SUTRs_content_seq.append(cached_seq)
                seq = None
                continue

            #Now check the motif
            motif_seq, motif_end, status = check_motifs(seq,
                                                        motif_dict,
                                                        min_motif_length,
                                                        max_motif_length,
                                                        linker,
                                                        mis_motif,
                                                        mis_linker)
            if status == "Success":
                matched_motifs_seq.append(motif_seq)
                number_motifs += 1
                seq = seq[motif_end:]

            elif status == "Linker Fail" or status == "Motif Fail" or status == "Multiple Matches Fail":

                SUTRs_failed_ID_SUTR.append(seq_id)
                SUTR_failed_problem.append(status)
                #E.debug((seq_id, " %s after %i motifs at %s best match was %s" % (status, number_motifs,seq, motif_seq)))
                seq = None
                ambiguous += 1
                continue

            #elif status == "Multiple Matches Fail":
                # this_motif = random.choice(motif_seq)
                # matched_motifs_seq.append(this_motif)
                # number_motifs += 1
                # several += 1
                # seq = seq[motif_end:]

    data = {
        'ID_SUTR': SUTRs_content_ID_SUTR,
        'UMI_SUTR': SUTRs_content_UMI_SUTR,
        'length':SUTRs_content_length,
        'NumberOfMotifs':SUTRs_content_NumberOfMotifs,
        'MotifsOrder':SUTRs_content_MotifsOrder#,
        #'Sequence':SUTRs_content_seq
    }
    SUTRs_content = pd.DataFrame(data)
    
    SUTRs_content.to_csv(os.path.join(options.out_dir, options.out_pre + ".sutrcontent.tsv"),
                        sep="\t",
                        index = False, header=False)

    data = {
        'read_name': SUTRs_failed_ID_SUTR,
        'problem':SUTR_failed_problem
    }

    SUTRs_failed = pd.DataFrame(data)

    SUTRs_failed.to_csv(os.path.join(options.out_dir, options.out_pre + ".failed.tsv"),
                        sep="\t",
                        index = False, header=False)

    #Final log file
    logging = ["Total number of reads: %i" % n,
               "Total failed reads: %i" % len(SUTRs_failed),
               "Failed because empty vector: %i" % SUTR_failed_problem.count("Empty vector"),
               "Failed because fully reversed UTR: %i" % SUTR_failed_problem.count("Fully reversed SUTR"),
               "Failed because contains one or more reverse motifs: %i" %SUTR_failed_problem.count("RE sites present: wrong direction insertion"),
               "Failed because of ambiguity in linker/motif (leads to no match): %i" % ambiguous,
               "Failed because no sequence downstream of insert: %i" %SUTR_failed_problem.count("Didn't detect sequence downstream of insert"),
               "Failed because start with linker+downstream: %i" %SUTR_failed_problem.count("Linker + downstream at start/middle of sequence"),
               "Number of passed reads: %i" %(n-len(SUTRs_failed)),
               "Number of times several motifs macthed a sequence (Now 0 because no random one chosen anymore): %s" % several,
               '''List of motifs matching the linker with 1 mismatch: %s''' % (', '.join(linker_ambiguity) if linker_ambiguity else 'None'),
                '''Number of paired motifs ambiguous between each other: %s''' % len(motifs_ambiguity)]

    logfile = open(os.path.join(options.out_dir, options.out_pre + "_stats.txt"), "w")
    for l in logging:
        logfile.write(l + "\n")
    logfile.close()


    # write footer and output benchmark information.
    E.stop()


if __name__ == "__main__":
    sys.exit(main(sys.argv))
