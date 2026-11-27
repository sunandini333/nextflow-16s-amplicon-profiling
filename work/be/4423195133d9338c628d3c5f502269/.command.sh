#!/bin/bash -ue
run_dada2.R \
    raw_reads \
    rdp_train_set_18.fa.gz \
    rdp_species_assignment_18.fa.gz \
    4 \
    140 \
    140
