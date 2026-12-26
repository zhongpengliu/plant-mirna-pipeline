"""Set Bowtie threads separately in the official sRNAminer 1.1.2 entry."""
import sys

from Alignment_Part import alignment
from sRNAminer.sRNAminer import main


if __name__ == "__main__":
    bowtie_threads = int(sys.argv.pop(1))
    original_align = alignment.align

    def align(index, input_fasta, thread, locate, mis_num, dir_path):
        return original_align(index, input_fasta, bowtie_threads, locate, mis_num, dir_path)

    alignment.align = align
    main()
