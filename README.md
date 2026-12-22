# MS-DArT-seq

> [!WARNING]
> **This code has changed since publication.**
>
> All updates in this maintenance revision are based on an AI-assisted review. Treat the revised code and its results with caution. Validate them independently before scientific use. Corrections to coordinates, counts, consensus calls and WGBS validation can change results. Testing used synthetic data only. The published results have not been revalidated.
>
> **For the original code as published**, use [commit `b95089170a664c9a992655c8e546f441cbff1fdc`](https://github.com/wendelljpereira/ms-dart-seq/tree/b95089170a664c9a992655c8e546f441cbff1fdc) and the software versions listed below.

## Reproduce the published analysis

The [PLOS ONE article](https://doi.org/10.1371/journal.pone.0233800) was published on June 4, 2020. It links to this repository without specifying a commit. The November 18, 2019 snapshot above was the latest commit at publication. It preserves the files available then. The precise run environment and inputs still matter.

Use a separate checkout for that version so generated files from the two workflows stay separate.

```sh
git clone https://github.com/wendelljpereira/ms-dart-seq.git ms-dart-seq-published
cd ms-dart-seq-published
git switch --detach b95089170a664c9a992655c8e546f441cbff1fdc
```

[Study data on Figshare](https://doi.org/10.6084/m9.figshare.10305431) · [Download the publication snapshot as a ZIP](https://github.com/wendelljpereira/ms-dart-seq/archive/b95089170a664c9a992655c8e546f441cbff1fdc.zip)

## Run the maintained workflow

See the [maintenance guide](MAINTENANCE.md) for inputs, commands, changes that can affect results, synthetic regression tests and limitations. Record the commit, inputs, configuration and installed versions for any new analysis.

## Software used for the published analysis

* [R](https://cran.r-project.org/) : **3.5.1**  
* [trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) : **0.36**  
* [bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) : **2.3.5**  
* [samtools](http://samtools.sourceforge.net/) : **1.8**  
* [bedtools](https://bedtools.readthedocs.io/en/latest/) : **2.27.1**  
* [subread](http://subread.sourceforge.net/) : **1.6.2**  
* [fastqc](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) : **0.11.4**  

## R packages used for the published analysis

* [alluvial](https://cran.r-project.org/web/packages/alluvial/index.html): **0.1.2**  
* [berryFunctions](https://cran.r-project.org/web/packages/berryFunctions/index.html): **1.18.2**  
* [corrplot](https://cran.r-project.org/web/packages/corrplot/index.html): **0.84**  
* [data.table](https://cran.r-project.org/web/packages/data.table/index.html): **1.12.2**  
* [docopt](https://cran.r-project.org/web/packages/docopt/index.html): **0.6.1**  
* [doMC](https://cran.r-project.org/web/packages/doMC/index.html): **1.3.5**  
* [dplyr](https://cran.r-project.org/web/packages/dplyr/index.html): **0.8.3**  
* [foreach](https://cran.r-project.org/web/packages/foreach/index.html): **1.4.4**  
* [gdata](https://cran.r-project.org/web/packages/gdata/index.html): **2.18.0**  
* [ggfortify](https://cran.r-project.org/web/packages/ggfortify/index.html): **0.4.6**  
* [ggplot2](https://cran.r-project.org/web/packages/ggplot2/index.html): **3.2.1**  
* [ggsci](https://cran.r-project.org/web/packages/ggsci/index.html): **2.9**  
* [ggthemes](https://cran.r-project.org/web/packages/ggthemes/index.html): **4.2.0**  
* [googleVis](https://cran.r-project.org/web/packages/googleVis/index.html): **0.6.3**  
* [gridExtra](https://cran.r-project.org/web/packages/gridExtra/index.html): **2.3**  
* [gridGraphics](https://cran.r-project.org/web/packages/gridGraphics/index.html): **0.4.1**  
* [Matching](https://cran.r-project.org/web/packages/Matching/index.html): **4.9.6**  
* [plyr](https://cran.r-project.org/web/packages/plyr/index.html): **1.8.4**  
* [RColorBrewer](https://cran.r-project.org/web/packages/RColorBrewer/index.html): **1.1.2**  
* [reshape2](https://cran.r-project.org/web/packages/reshape2/index.html): **1.4.3**  
* [sjstats](https://cran.r-project.org/web/packages/sjstats/index.html): **0.17.6**  
* [splitstackshape](https://cran.r-project.org/web/packages/splitstackshape/index.html): **1.4.8**  
* [stringr](https://cran.r-project.org/web/packages/stringr/index.html): **1.4.0**  
* [tidyr](https://cran.r-project.org/web/packages/tidyr/index.html): **1.0.0**  
* [tidyverse](https://cran.r-project.org/web/packages/tidyverse/index.html): **1.2.1**  
* [VennDiagram](https://cran.r-project.org/web/packages/VennDiagram/index.html): **1.6.20**  
* [AnnotationForge](https://bioconductor.org/packages/release/bioc/html/AnnotationForge.html): **1.24.0**  
* [biomaRt](https://bioconductor.org/packages/release/bioc/html/biomaRt.html): **2.38.0**  
* [clusterProfiler](http://bioconductor.org/packages/release/bioc/html/clusterProfiler.html): **3.10.1**  
* [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html): **1.22.2**  
* [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html): **3.24.3**  
* [GenomicRanges](https://bioconductor.org/packages/release/bioc/html/GenomicRanges.html): **1.34.0**  
* [ggbio](https://bioconductor.org/packages/release/bioc/html/ggbio.html): **1.30.0**  
* [Gviz](https://bioconductor.org/packages/release/bioc/html/Gviz.html): **1.26.5**  
* [rtracklayer](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html): **1.42.2**
