

To obtain the estimated cell number for the sequenced metagenomics data sets, the microbial community assemblage should be gained using 16S information and copy number correction should also be performed for microbes in samples. We apply a method by direct aligning reads against 16S rRNA gene hyper variable regions (HVRs) database to capture all the reads belonging to the hyper variable region and then generate the microbial community assemblages with these 16S HVRs, finally we perform copy number correction by Copyrighter database. Steps to fulfill this function:

1. Construct 16S rRNA gene hyper variable region database  
2. Using [usearch](http://www.drive5.com/usearch/) to capture all the potential reads alignment with 16S rRNA hyper variable gene database  
3. Taxonomy assignment of these reads aligned to database and obtain the microbial community
4. Copy number correction by [CopyRighter](https://github.com/fangly/AmpliCopyrighter) data base and generate estimated cell number for shotgun metagenomics data sets  

_We add all these functions into our ublastx_stage_one pipeline by a parameter -c, Ublastx do not perform copy number correction by default, users need to activate it by setting the option -c in ublastx_stage_one_ 

**Constructing 16S rRNA gene hyper variable regions (HVRs)  database from Greengene database**
 
To construct the HVRs database, we substrate the HVRs from Greengene database (gg_13_5) to obtain the database by primer matching. The process contain three steps: 

1. Find the HVRs by exact matching of primer sets; forward and reverse primers are both exactly match.
2. For those sequences in Greengene database non-exact matched primers , using [fuzznuc] (http://emboss.sourceforge.net/apps/cvs/emboss/apps/fuzznuc.html) in EMBOSS6.6.0.0 to perform pattern searching of primers against sequences by allowing 1 mismatch in primers.
3. Unique the obtained HVRs to get the HVRs database and applying the lowest common ancestral (LCA) algorithm to assign each unique HVRs sequences 

_The chosen of which hyper variable region is relay on the sequencing strategies users apply. For example, for a library size of 300 bps and 100 bps pair-end sequencing strategy, pair-end reads cannot be merged to make the reads longer. Only hyper variable region with equivalent length of 100 bps are appropriate to extract from this data set. Currently we only support 16S rRNA V6 hyper variable database because now most sequenced metagenomis data sets are 100 pair-end illumina sequencing and the library size always around 300 bps. The two paired reads cannot be merged to make the sequences longer, so the most appropriate region is V6. However, **our pipeline can be easily expanded to support other hyper variable regions or even multi hyper variable regions according to users's sequencing strategies**. For library size of 450 bps and 300 bps Illumina Miseq pair-end sequencing strategy, the length of the merged sequences could be averagely 450 bps, so for this data set, other longer hyper variable regions like (V3, V4, V8, V34) can be extracted to estimate the microbial community structure. ._   

The finally obtained 16S RefHVR.V6 cover **97.5%** sequences of gg_13_5, i.e. 1,230,962 out of 1,262,986. After unique all the V6 sequences, we obtained 143,079 unique 16S V6 HVRs. The taxonomy of each unique V6 variable is generated according to lowest common ancestor (LCA) for all the full length 16S contain the same V6 region.     
The HVRs V6 database can be download: [RefHVR.V6](https://github.com/biofuture/Ublastx_stageone/blob/master/DB/RefHVR.V6.fa) and [RefHVR.V6.taxonomy](https://github.com/biofuture/Ublastx_stageone/blob/master/DB/RefHVR.V6.taxonomy.txt). We will support other hyper variable regions in the future.

**Detail steps to construct the hyper variable database, the files could be download from ftp://smile.hku.hk/Ublastx_cellnumbersimulation_datasets/HyperV , shell file hyper_extract.sh contain all the steps**     

_1. Divided Greengene database into Bacteria and Archaea domain and perform exact matching by primer sets_
 
    perl -e 'open(I, "gg_13_5_taxonomy"); while(<I>){chomp; @m = split(/\t/, $_);  if($m[1] =~ m/^k__Bacteria/){ $hash{$m[0]} = "B"; }elsif( $m[1] =~ m/^k__Archaea/){ $hash{$m[0]} = "A";}else{ die "$m[1]\n";}  }   open(II, "gg_13_5.fasta"); open(BAC, ">gg_13_5_bacteria.fa"); open(ARC, ">gg_13_5_archaea.fa"); while($n=<II>){$s=<II>; chomp($n); $n =~ s/^>//; if(exists $hash{$n}){ if($hash{$n} eq "B"){ print BAC ">$n\n$s"; }elsif($hash{$n} eq "A"){ print ARC ">$n\n$s"; }   }else{die "$n\n";}  }   '
    grep ">" gg_13_5_bacteria.fa -c
    #1242330   98.36 % of total
    grep ">" gg_13_5_archaea.fa -c
    #20656     1.164% of total    
_2. Extract exact match of forward and reverse primers for Bacteria and Archaea_  
    
    #for bacteria
    perl extract_HVRs.pl bacteria_v6.primer.txt gg_13_5_bacteria.fa gg_13_5_bacteria_primermatch_v6.fa     gg_13_5_bacteria_primernotmatch_v6.fa
    grep ">" gg_13_5_bacteria_primermatch_v6.fa -c
    #1063772
    grep ">" gg_13_5_bacteria_primernotmatch_v6.fa -c
    #178558

    #for archaea
    perl extract_HVRs.pl archea_v6.primer.txt gg_13_5_archaea.fa gg_13_5_archaea_primermatch_v6.fa   gg_13_5_archaea_primernotmatch.fa
    grep ">" gg_13_5_archaea_primermatch_v6.fa -c
    #9959
    grep ">" gg_13_5_archaea_primernotmatch.fa -c
    #10697

primer sets used to extract hyper variable v6; for Bacteria 4 forward primer and 1 reverse primer; for Archaea 1 forward and 1 reverse primer. The primer sets are referred to [VAMPS Amplification Primers](https://vamps.mbl.edu/resources/primers.php)

Bacteria:   967(F) 1046(R)  
Forward CTAACCGANGAACCTYACC  
Forward CNACGCGAAGAACCTTANC  
Forward CAACGCGMARAACCTTACC  
Forward ATACGCGARGAACCTTACC  
Reverse CGACRRCCATGCANCACCT 

Archaea:    958(F) 1048(R)  
Forward AATTGGANTCAACGCCGG  
Reverse CGRCRGCCATGYACCWC 

_3. For non-matched sequences we use fuzznuc to align primer to sequences by allowing maximum mismatch of 1 bases_
 
    #3.1 for archaea forward
    fuzznuc -sequence gg_13_5_archaea_primernotmatch.fa -pattern  AATTGGANTCAACGCCGG -pmismatch 1 -outfile archea_v6_fuzznum_1mismatch_forward.out
    #for archaea reverse
    fuzznuc -sequence gg_13_5_archaea_primernotmatch.fa -pattern "CG[GA]C[GA]GCCATG[TC]ACC[AT]C" -pmismatch 1 -outfile archea_v6_fuzznum_1mismatch_reverse.out -complement 1
    #for bacteria forward
    fuzznuc -sequence gg_13_5_bacteria_primernotmatch_v6.fa -pattern "CTAACCGANGAACCT[TC]ACC" -pmismatch 1 -outfile gg_13_5_bacteria_primernotmatch_v6_forward_CTAACCGANGAACCTYACC.out 
    fuzznuc -sequence gg_13_5_bacteria_primernotmatch_v6.fa -pattern "CNACGCGAAGAACCTTANC" -pmismatch 1 -outfile gg_13_5_bacteria_primernotmatch_v6_forward_CNACGCGAAGAACCTTANC.out 
    fuzznuc -sequence gg_13_5_bacteria_primernotmatch_v6.fa -pattern "CAACGCG[AC]A[GA]AACCTTACC" -pmismatch 1 -outfile gg_13_5_bacteria_primernotmatch_v6_forward_CAACGCGMARAACCTTACC.out 
    fuzznuc -sequence gg_13_5_bacteria_primernotmatch_v6.fa -pattern "ATACGCGA[GA]GAACCTTACC" -pmismatch 1 -outfile gg_13_5_bacteria_primernotmatch_v6_forward_ATACGCGARGAACCTTACC.out 
    #for bacteria reverse
    fuzznuc -sequence gg_13_5_bacteria_primernotmatch_v6.fa -pattern "CGAC[GA][GA]CCATGCANCACCT" -pmismatch 1 -outfile gg_13_5_bacteria_primernotmatch_v6_reverse_CGACRRCCATGCANCACCT.out -complement 1

_4.Parse the fuzznuc results and extract those sequences fitting the 1 mismatch criteria_       

    perl union_fuzznuc_v6_forward.pl  gg_13_5_bacteria_primernotmatch_v6_forward.list gg_13_5_bacteria_primernotmatch_v6_reverse.list gg_13_5_bacteria_primernotmatch_v6_forward.locs gg_13_5_bacteria_primernotmatch_v6_reverse.locs gg_13_5_bacteria_archaea_notmatch_v6.fa gg_13_5_bacteria_primernotmatch_v6_finally_nomatch.fa gg_13_5_bacteria_primernotmatch_v6_1maxmum_mismatch.fa

_5. Generate the final retrived V6 sequences from gg_13_5_        

    cat gg_13_5_archaea_primermatch_v6.fa gg_13_5_bacteria_primernotmatch_v6_1maxmum_mismatch.fa gg_13_5_bacteria_primermatch_v6.fa > gg_13_5_bacteria_archaea_retrived_v6.fa

_6. Unique the obtained V6 fasta_  

    mothur "#unique.seqs(fasta=gg_13_5_bacteria_archaea_retrived_v6_removeN_wronglength.fa)"

_7. Generate hyper variable regions taxonomy information based on local common ancestor (LCA) algorithm_   

    perl unique_tax.pl gg_13_5_taxonomy gg_13_5_bacteria_archaea_retrived_v6_removeN_wronglength.names gg_13_5_bacteria_archaea_retrived_v6_removeN_wronglength.taxonomy.txt

Finally, we obtained the Greengene 16S rRNA gene reference V6 database: [RefHVR.V6](https://github.com/biofuture/Ublastx_stageone/blob/master/DB/RefHVR.V6.fa) and [RefHVR.V6.taxonomy](https://github.com/biofuture/Ublastx_stageone/blob/master/DB/RefHVR.V6.taxonomy.txt).

**Determine microbial community by extracting 16S rRNA gene hyper variable regions from shotgun metagnomics sequencing**

    usearch -ublast fq -db  RefHVR.V6.udb  -evalue 1e-5 -accel 0.5 -blast6out us16s2v6 -threads 4 -strand both  -maxaccepts 10 -query_cov 0.2 -target_cov 0.5 -id 0.9

A minimum coverage of reads (0.2) and target (0.5) of hyper variable are required to remove those too short fragment matching. A maximum of 10 hits for each reads were kept and the taxonomy of the read was obtained by finding the common taxonomy of 10 hit references. In details, we check whether the species assignment of the 10 hits have two third the same classification, if so, the read is assigned to the species, otherwise we check the upper level genus, and so on until we find the consistent taxonomy. Then the read is assigned to that taxon. Since there are fragment regions in reads contain the target hyper variable region, we also consider the length of these fragment regions while calculating the abundance of microbial community. The length was divided by the average of V6 lengh (66.2 bps) in database to scale the abundance.

**Extracted all reads belonging to the selected hyper variable regions**
    
    perl filter_16shvr.pl -a us16s1v6 -b us16s2v6 -c fa1 -d fa2 -o hyper_v6.match.out

**Obtain the microbial community**
    
    perl obtain_community.pl hyper_v6.match.out  RefHVR.V6_taxonomy.txt community.out

**Copy number correction**

  After obtaining the microbial community structure information, the CopyRigter Greengene database of Copy number of each lineage was used to correct abundance of each taxon and estimate the average copy number of the whole community. 

    perl copy_correction.pl  community.out Copyrighter_db_gg.txt community.average.copy.txt

These functions are all incorporated into the Ublastx_Stage_one pipeline and can be found in directory bin/





  
