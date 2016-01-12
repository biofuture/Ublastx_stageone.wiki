New release of Ublastx Version 1.2

**1. adding a method to obtain microbial community structure from the shotgun metagenomics data set.**  
**2. adding copy number correction using Copyrighter database and normalize ARGs abundance by cell number.**  


Welcome to the Ublastx_v1.2 wiki!

To run Ublastx, users should download the stage one source code into local computer system and upload the generated files for stage two onto our Galaxy analysis platform (http://smile.hku.hk/SARGs). 

##**What does Ublastx do:**   
1. Fast environmental searching of antibiotic resistant gene in metagenomics data sets.   
2. Generate mother table of type and sub-type level ARGs of users samples and a merged sub-type level mother table    
3. Generate a PcoA of users samples with other typical environment samples such as human gut, ocean and sediment to show the relationship of user concerned samples with already sequenced environment.

###clone source code into local computer
    git clone  git@github.com:biofuture/Ublastxv1.1_stageone.git  
###Prepare the meta-data file of your samples
 To run the stage one pipeline, users need to prepare relative meta-data.txt file and put all the pair-end fastq file into one directory  
Example of meta-data file **meta-data.txt**  Tips:   
* You need keep the first and second column's name as SampleID and Name
* The SampleID are required to be numbers counting from 1 to 2 to 3 etc.
* Category is the classification of your samples into groups and we will colored your samples in PcoA by this informaton
* The meta-data table should be separated by tabular for each of the items 
* The Name of each sample should be the fastq file names for your pair-end Illumina sequencing data, your fastq files will automatically be recognized by Name_1.fq and Name_2.fq, so you need to keep the name consistent with your fq file name. (if you files are end with .fastq or .fasta, you need to change them to end with .fq or .fa)

SampleID | Name | Category | Librarysize
---------|------|-----------|------------ 
 1       | STAS | ST  |         300  
 2       | SWHAS104 | SWH  |         300

###Stage one pipeline

When meta-data.txt is prepared, then put all your fastq files into one directory in your local system (notice the name of your fastq files should be Name_1.fq and Name_2.fq). your can give -h to show the help information. Examples could be found in source directory example, in example directory run test:   

`../ublastx_v1.1_stage_one  -i inputfqs -o testoutdir -m meta-data.txt`   
    
    Usage: ./ublastx_stage_one -i <Fq input dir> -m <Metadata_map.txt> -o <output dir> -n [number of threads] -f [fa|fq] -z -h  -c    
        -i Input files directory, required
        -m meta data file, required
        -o Output files directory, default current directory
        -n number of threads used for usearch, default 1
        -f the format of processed files, default fq
        -z whether the fq files were .gz format, if -z, then firstly gzip -d, default(none) 
        -c This option fulfill copy number correction by Copywriter database to transfrom 16S information into cell number [ direct searching hyper variable region database by usearch]
        -h print this help information 

This step will search reads against Structural ARG database and 16 greengene non-redundant 85 OTUs database to identify potential ARG reads and 16S reads. This step will generate searching results files for each fastq.  This step also obtain the microbial community structure information of samples by searching against hyper-variable region database, and then perform copy number correction using Copyrighter copy number database (release date) to finally estimate the cell number of samples.
 
Then using another scripts, we will generate the files for stage two of Ublastx.   
` perl merge_extracted_fa_update_metadate.pl  <Indir> <outdir> <meta_data_in> <meta_data_out> <extracted fasta>`  

* \<Indir\> is the input directory of your fastq files
* \<outdir\> is the testourdir
* \<meta_data_in\> is the meta-data.txt
* \<meta_data_out\> is the meta-data file for stage two analysis
* \<extracted fasta\> is the potential reads from all users metagenomics datasets

The above script will merged all the extracted potential ARG reads into one fasta file and add three column size of each sample (# of reads) , 16S copies (# of reads) and cell number into meta-data file to generate the meta_data_online.txt
 
The example runs like this, in directory example/ after running stage one pipeline  
`perl ../merge_extracted_fa_update_metadate.pl  inputfqs testoutdir meta-data.txt meta-data-online.txt extracted.merge.fasta`  

The meta-data-online.txt looks like this 

SampleID | Name | Category | Librarysize | #ofreads | #of16Sreads| #ofCell
---------|------|-----------|------------|----------|-------|-------- 
 1       | STAS | ST  |         300  |
 2       | SWHAS104 | SWH  |         300  |

###Stage two pipeline on Galaxy system and download results

Go to http://147.8.134.193:4432 and using the module ARG_Annotation.  

1. Using Get data module to upload the extracted fasta file and meta_data_out file generated in stage one into Galaxy  
2. Click ARG_Annotation and select your uploaded files  
3. For \"Column in Metadata:\" chose the column you want to classify your samples  

Click submit and you can find four output files for your information

After a while or so, you will notice that their are four files generated for your information.  
 
1. PcoA figures of your samples and other environment samples  
2. Other three tabular mother tables which including the profile of ARGs type and sub type information, as long as with other environment samples mother table  



 