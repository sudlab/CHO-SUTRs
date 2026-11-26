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
    - [PREFIX]_singleton_counts.tsv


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

"-o", "--output-directory: path to directory where outputs are written
"-p", "--output-prefix": Output prefix


'''
import sys
import cgatcore.experiment as E
import cgatcore.iotools as iotools
import pandas as pd
import regex
from umi_tools import UMIClusterer
import os
import random
import ast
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
    parser.add_option("-o", "--output-directory", dest="out_dir", type=str,
                        help="Full path directory where outputs are written")
    parser.add_option("-p", "--output-prefix", dest="out_pre", type=str,
                        help="Output prefix")
    parser.add_option("-a", action="store_true", dest="all_frag",
                        help="Indiciate if this is the last fragment")
    parser.add_option("-b", "--num_reads", dest="numReads", type=int,
                        help="Number of reads associated with a table of SUTRs")

    parser.set_defaults(
        motifs="/data/highstab_Ts.list",
        out_dir="./",
        out_pre="out"
    )

    # add common options (-h/--help, ...) and parse command line
    (options, args) = E.start(parser, argv=argv)


    def sUTR_iter(names):
        '''Load data line by line and iterate over unique sUTRs'''
        current_sutr = None
        lines = list()
        #Loop through sorted by sUTR file
        for line in options.stdin:
            line = line.rstrip("\n")
            fields = line.split("\t")
            #Check if same sUTR, if not get out of def and run UMI
            if current_sutr is not None and current_sutr != fields[4]:
                SUTRs_content = pd.DataFrame(lines, columns=names)
                yield (SUTRs_content)
                lines = list()
            #Otherwise append sUTR
            current_sutr = fields[4]
            lines.append(fields)
        SUTRs_content = pd.DataFrame(lines, columns=names)
        yield (SUTRs_content)
    

    column_names = ["ID_SUTR", "UMI_SUTR", "length", "NumberOfMotifs", "MotifsOrder"]

    #UMI function
    clusterer = UMIClusterer(cluster_method="directional")

    numReads = options.numReads
    counter = 0
    singletons = 0
    singletons_excluding_singles = 0
    num_clusters = 0
    num_clusters_excluding_singles = 0
    avg_umi_per_utr = []
    avg_umi_per_utr_excluding_singles = []
    sutr_counts = []
    singleCount_singleUMI = 0
    numSingleCounts = 0



    for s in sUTR_iter(names = column_names):
    #SUTRs_content['MotifsOrder'] = SUTRs_content['MotifsOrder'].apply(ast.literal_eval)
    #SUTRs_content['Sequence'] = SUTRs_content['MotifsOrder'].apply(lambda x: ''.join(x))
        counter += 1
        s['UMI_SUTR'] = s['UMI_SUTR'].str.encode('utf-8')
        group_dict = s.groupby(["UMI_SUTR"]).count().to_dict()['MotifsOrder']
        E.debug("Group %i contains %i UMIs" %(counter, len(group_dict)))
        clustered_umis = clusterer(group_dict, threshold=1)

        reads_per_cluster = dict()
        # iterate over each cluster
        for cluster in clustered_umis:
            # calc total reads for each cluster and store with the key UMI
            reads_per_cluster[cluster[0]] = sum(group_dict[umi] for umi in cluster)
        # count how many clusters of a single reads
        singletons_tracker = 0 
        for value in reads_per_cluster.values():
            if value == 1:
                singletons += 1
                #track n of singleton per sUTR
                singletons_tracker += 1

        #Track if only a singleton UMI for that sUTR
        if len(clustered_umis) == 1 and singletons_tracker == 1:
            flag_single_umi = 1
            singleCount_singleUMI += 1
        else:
            flag_single_umi = 0
        # Tracking total number of clusters
        num_clusters += len(reads_per_cluster)

        #dedup counts
        counts = len(clustered_umis)
        avg_umi_per_utr.append(counts) # append the count to a list of counts for all utrs
        
        sutr_counts.append(["sUTR_%i" % counter,
                            s.iloc[0]["MotifsOrder"],
                            s.iloc[0]["length"],
                            s.iloc[0]["NumberOfMotifs"],
                            counts,
                            flag_single_umi])

        # If there's only one count, skip this UTR for the "excluding single counts" calculations
        if counts == 1:
            numSingleCounts += 1 #Track the number of utrs with a single count
            continue  # Skip this UTR

        # For excluding single counts: count clusters and sum UMIs, omitting UTRs where the only single count
        for value in reads_per_cluster.values():
            if value == 1:
                singletons_excluding_singles += 1
        num_clusters_excluding_singles += len(reads_per_cluster)
        avg_umi_per_utr_excluding_singles.append(counts)

    #with single counts
    sumCounts = sum(avg_umi_per_utr)
    avg_umi_per_utr = sum(avg_umi_per_utr) / len(avg_umi_per_utr)

    #without single counts
    sumCounts_excluding_singles = sum(avg_umi_per_utr_excluding_singles)
    avg_umi_per_utr_excluding_singles = sum(avg_umi_per_utr_excluding_singles) / len(avg_umi_per_utr_excluding_singles)


    if options.all_frag:
        ### Give me a table of sutr counts and a log ###
        sutr_counts_df = pd.DataFrame(sutr_counts, columns = ("sUTR_ID",
                                                          "MotifsOrder",
                                                          "length",
                                                          "NumberOfMotifs",
                                                          "counts",
                                                          "IsUniqueSingletonUMI"))
        file_pre = options.out_pre.split("/")[0] + "/" + options.out_pre.split("/")[1].split(".")[0]

        sutr_counts_df.to_csv(os.path.join(options.out_dir, file_pre + "_sUTR_counts.tsv"),
                         sep="\t",
                         index = False)

        #Final log file
        logging = [
                "Number of unique UTRs: %i" % len(sutr_counts_df),
                "Ratio of singletons to total number of UMI clusters: %f" %(singletons/num_clusters),
                "Average UMIs per UTR: %i" % avg_umi_per_utr,
                "Ratio of singletons to clusters (excluding singletons): %f" % ((singletons_excluding_singles) / num_clusters_excluding_singles),
                "Average UMIs per UTR (excluding singles): %i" % avg_umi_per_utr_excluding_singles]

        logfile = open(os.path.join(options.out_dir, file_pre + "_stats.txt"), "w")
        for l in logging:
            logfile.write(l + "\n")
        logfile.close()


    ### Give me a table of singleton/unique utr counts ###

    results_df = pd.DataFrame({'Singletons': [singletons],
                                'Unique_UTRs': [counter],
                                'Read_Count': [numReads],
                                'UMI_Count': [sumCounts],
                                'SingleCount_SingleUMI': [singleCount_singleUMI],
                                'SingleCounts': [numSingleCounts],
                                'Percent_singleton_per_Counts': [round((singletons/sumCounts)*100, 2)]})

    results_df.to_csv(os.path.join(options.out_dir,
                      options.out_pre +"empiricalCounts.tsv"),
                      sep="\t",
                      index = False)

    E.stop()


if __name__ == "__main__":
    sys.exit(main(sys.argv))
