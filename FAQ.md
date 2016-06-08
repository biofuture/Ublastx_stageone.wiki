This page include the frequently asked questions:

**1. Why the usearch stop working as out of memory?**    

   **A:** As 32 bit usearch only work with  small data sets with memory requirement less than 4Gbs, if the memory exceeds 4Gbps, 64 bit usearch should be used, or users can split there input files into smaller ones.    

**2. Where to download the CARD and ARDB database?**    
    
   **A:** The original sequence files should be download by users from the websites from CARD and ARDB. The links are  [CARD](https://card.mcmaster.ca/download/0/broadsteet-v1.0.1.tar.gz) and [ARDB](ftp://ftp.cbcb.umd.edu/pub/data/ARDB/ardbAnno1.0.tar.gz), respectively.

**3. Whether Ublastx could process single end fastq files or not?**    

   **A:** Currently Ublastx could only process pair-end metagenomics sequences. There are optional ways to process single end sequences. As Ublastx currently do not consider the pair-end relationship and process reads separately, one way is that users can split the single end sequences into two files and pretend that the two separated files are a pair, the pipeline could run without any problem.
