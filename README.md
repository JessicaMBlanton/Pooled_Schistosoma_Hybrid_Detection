# Pooled Schistosoma Hybrid Detection

#### This repository contains workflows documenting programs and commands for:

1. (extraction of ITS from barrnap boundaries, COX1 from NCBI annotations)
1. [Identification of reference species-indicative SNVs](code/01_Determination_of_reference_variants.md)  
1. [Processing of sequence reads](code/02_Read_processing.md)
1. [Variant calling with FreeBayes](code/03_Variant_calling.md)
1. [Identification of off-target host amplification](code/04_Non_Schistosoma_read_mapping.md)
1. [Estimate primer set contributions to off-target amplification](code/05_NonSchisto_primer_source.md)

Static versions of these documents will be made available [here](https://zenodo.org/records/25389004?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc5NzYwNzc5NCwiZXhwIjoxODMwMjk3NTk5fQ.eyJpZCI6IjMzMWNjODk3LWIzYjMtNDgxNS1iOTk0LTczNTUzNWUwYjZjMSIsImRhdGEiOnt9LCJyYW5kb20iOiJlOWEwNzk1NzIyYWJkYjQ5ZjhjNTlmZTk0YTUwMmVmZiJ9.W_Umcx7vcHMv_YiLmpoGiEmBZFS0m4gBEnWuSx3flfYApguui2MarOhCUh5WnW_Dw6dnxTHgCeeG0z-d1bAQYg) on publication.

Raw nanopore sequence data is available from NCBI's SRA under project **PRJNA1267183**


---

*Priority was given to providing documentation for those processes which could not be done in say, excel: i.e. These workflows address handling of large files and specialize bioinformatics programs*.

*Downstream analysis commands from R (time permitting): 
When figures and tables are finished, walk through each to identify other code that should be posted, especially if it is important but too complex to be in methods section (none comes to mind)*
