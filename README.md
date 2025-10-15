# CNVKit Pipeline


Authour: Shashwat Sahay(shashwat.sahay@charite.de)


Since the batch command shows a disparity with when compared to running command individually in CNVkit 
https://github.com/etal/cnvkit/issues/935

Here is a snakemake pipeline that runs cnvkit commands individually with the goal of providing reasonable default same as CNVkit default while allowing user to have some degree on flexibility

Please note currently this pipeline is still in testing phase with incremental update being provided as and when necessary. Please report enhancments, feature request and bug via the issue board


# Prerequisites

To run the pipeline make sure you have a working snakemake installation in a conda environment. We highly recommend using miniforge3 instead of any other alternatives conda!!!
Please follow this guide on how to install [mamba](https://mamba.readthedocs.io/en/latest/installation/mamba-installation.html)



Clone this repository with command

```
git clone https://github.com/HiDiHlabs/CnvKit-snakemake.git
```

And change to directory

```

cd CnvKit-snakemake
```


## Recommended Installation

Please create a conda environment

```
mamba env create -f workflow/envs/cnvkit-base
```



# Pipeline Preparation

### !!! Important !!!

## Config file
To start the pipeline certain configurations must be made in the template config ```config/config.yaml```. It is recommended for each run of the pipeline a new config file be created based on the template. It is also remcommended that the config file is stored in the output folder

Please modify the entry for

1. `genome`: absolute path to reference geneome fasta 
2. `germline`: absolute path to 1000G germline database please version match this with the genome
3. `logdir`:  path to log directory
4. `map_file`: cnvkit access file please version match this with the genome
5. `normal_bam_file`: list of control samples pleease provide all controls from the same kit here in our experience using a pooled reference leads to better results
6. `pid`: patient id please set this as a string for now
7. `rg_tumour`: sample id as is present in the mutation calls
8. `target_file`: bait file for the library prep kit
9. `tumour_bam_file`: bam (can be cram haven't tested) file for the tumour sample
10. `tumour_sample`: # tumour sample name 
11. `vcffilepath`: Please provide a combined germline+somatic calls mutect2 input directly works strelka please combine germline and somatic call output
12. `workdir`: # absolute path to working directory

### optional tags
13. `notfilterCI`: # optional tag we find setting it true provides for better segmentation please set on a case to case basis
14. `purity_ploidy`: since purecn produces ploidy at non integer level it might become relevant to adjust purity a little higher or lower levels
15. `reference`: # since reference for all normal_file should be created once and we should try to reuse it. *This is not a tested feature as of now*

# Running the pipeline 

Please have a look inside cnvKit.ipynb for futher instructions

