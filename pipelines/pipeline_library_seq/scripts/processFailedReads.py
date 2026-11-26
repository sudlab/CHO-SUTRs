from Bio import SeqIO
from Bio.Seq import Seq
import gzip
from itertools import islice
import regex
import sys
import os
import cgatcore.experiment as E
import cgatcore.iotools as iotools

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
    parser.add_option("-s", "--motif_mismatch", dest="mis_motifs", type=int,
                        help="Number of allowed mismatches in motifs, default is 1")
    parser.add_option("-n", "--linker_mismatch", dest="mis_linker", type=int,
			help="Number of allowed mismatches in linker, default is 0")
    parser.add_option("-z", "--min_linker", dest="num_linker", type=int,
			help="Min number of linker in too long reads")

    parser.set_defaults(
        motifs="/data/highstab_Ts.list",
        linker="TCTAGC"",
        RE1site="TCTAGA",
        RE2site="GCTAGC",
        out_dir=None,
        out_pre="out",
        upstream="AAACGGCCGGCC", 
        downstream="CCTGCAGGCGGGG",
        mis_motif = 1,
	      mis_linker = 0,
        num_linker = 6

    )

    # add common options (-h/--help, ...) and parse command line
    (options, args) = E.start(parser, argv=argv)

    linker = options.linker #sequence linker
    rev_linker = str(Seq(linker).reverse_complement())
    #List of possible motifs
    motifs = open(options.motifs).readlines()
    motifs = [s.strip() for s in motifs]
    max_motif_length = len(max(motifs, key=len))
    min_motif_length = len(min(motifs, key=len))
    before = (options.upstream)
    after = (options.downstream)
    siteRE1 = (options.RE1site)
    siteRE2 = (options.RE2site)
    mis_motif = options.mis_motif
    mis_linker = options.mis_linker
    nlink = options.num_linker

    no_insert = (linker+after)

    
    # Loop through the failed reads
    with gzip.open(options.fastq, 'rt') as interleaved_file:
      # Parse the interleaved FASTQ file
      records = SeqIO.parse(interleaved_file, 'fastq')
      
      num_reads = 0
      no_insert = 0
      empty_vec = 0
      rev_SUTR = 0
      rev_motifs = 0
      too_long = 0

      try:
        while True:
          read1 = next(records)
          read2 = next(records)
          
          if read1.id == read2.id:
            num_reads += 1
            
            seq1 = str(read1.seq)
            seq2 = str(read2.seq)
            
            # Calculate the combined length of seq1 and seq2
            combined_length = len(seq1) + len(seq2)

            #Detect if vector hybridized with itself
            if regex.search("(%s){s<=%i}(%s){e<=2}" % (linker,mis_linker,after), seq1) is not None:
              no_insert += 1
              continue
            
            #Detect if empty cloning vector
            if regex.search("(%s){s<=1}.{0,10}(%s){s<=1}(%s){e<=2}" % (siteRE1,siteRE2,after), seq1) is not None:
              empty_vec += 1
              continue

            #Detect if reads are too long to merge
            #Read1 Start with linker,motif,linker
                #Read2 has downstream, rev linker, motif, rev linker
                #contain >= 8 linkers
            if ((regex.search("^(%s){s<=1}.{%i,%i}(%s){s<=1}"%(linker,min_motif_length,max_motif_length,linker),seq1) is not None and\
                regex.search("(%s){e<=2}(%s){s<=1}.{%i,%i}(%s){s<=1}"%(str(Seq(after).reverse_complement()),rev_linker,min_motif_length,max_motif_length,rev_linker),seq2) is not None) and\
                (seq1.count(linker) >= nlink or seq2.count(rev_linker)>= nlink) ):
                too_long += 1
                continue
            
            #Detect if SUTR is completely flipped
             #Starts with RE1 and ends with RE2
            if regex.search("^(%s){s<=%i}.{%i,%i}(%s){s<=%i}" %(siteRE1,mis_linker,min_motif_length,max_motif_length,rev_linker,mis_linker), seq1) is not None and\
                regex.search("(%s){e<=2}(%s){s<=%i}.{%i,%i}(%s){s<=%i}"%(str(Seq(after).reverse_complement()),str(Seq(siteRE2).reverse_complement()),mis_linker,min_motif_length,max_motif_length,linker,mis_linker), seq2) is not None:
              rev_SUTR += 1
              continue
            
            #Detect if SUTR contains reverse motifs
            #Contains linker followed by siteRE1
                #Contains siteRE1 followed by rev linker
                #Contains siteRE2 followed by linker
                #Contains linker followed by siteRE2
            if regex.search("(%s){s<=%i}.{%i,%i}(%s){s<=%i}"%(linker,mis_linker,min_motif_length,max_motif_length,siteRE1,mis_linker),seq1) is not None or\
                regex.search("(%s){s<=%i}.{%i,%i}(%s){s<=%i}"%(str(Seq(siteRE2).reverse_complement()),mis_linker,min_motif_length,max_motif_length,linker,mis_linker),seq2) is not None or\
                regex.search("(%s){s<=%i}(%s){s<=%i}"%(rev_linker,mis_linker,str(Seq(siteRE2).reverse_complement()),mis_linker),seq2) is not None or\
                regex.search("(%s){s<=%i}.{%i,%i}(%s){s<=%i}"%(siteRE1,mis_linker,min_motif_length,max_motif_length,siteRE1,mis_linker),seq1) is not None or\
                regex.search("(%s){s<=%i}.{%i,%i}(%s){s<=%i}"%(linker,mis_linker,min_motif_length,max_motif_length,linker,mis_linker),seq2) is not None:
                rev_motifs += 1
                continue
            
           
      except StopIteration:
        # Stop iteration when reaching the end of the file
        pass
      remaining_reads = num_reads - no_insert - empty_vec - rev_SUTR - rev_motifs - too_long

      # Make a log for failed stats
      logging = ["Total number of reads that fail merging: %i" % num_reads,
   	        "Vector rehybridized: %i" % no_insert,
   	        "Empty cloning vector: %i" % empty_vec,
   	        "SUTR in reverse orientation: %i" % rev_SUTR,
   	        "SUTR contains reverse motif(s): %i" % rev_motifs,
		        "SUTR is too long: %i" % too_long,
   	        "Remaining unknown reads: %i" % remaining_reads]
   	  
      logfile_path = os.path.join(options.out_dir, options.out_pre + "_failed_stats.txt")
      with open(logfile_path, "w") as logfile:
          for l in logging:
              logfile.write(l + "\n")

      E.stop()

if __name__ == "__main__":
  sys.exit(main(sys.argv))
