#!/bin/bash
module load genometools/1.6.5
module load StdEnv/2023

gt gff3 -sort -tidy -retainids -addintrons yes features.gff > features_with_introns.gff 
