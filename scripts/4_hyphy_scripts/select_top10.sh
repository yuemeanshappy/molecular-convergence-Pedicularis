#!/bin/bash

INPUT="independent_absrel_output.csv"
OUTPUT="independent_top10_absrel_output.csv"

# Pass 1: Count trait frequencies ONCE and store them in an awk associative array
awk -F, '
    # First file: build the total counts map
    NR == FNR {
        if (NR > 1) trait_counts[$2]++
        next
    }
    
    # Second file: Print header
    FNR == 1 { print $0; next }
    
    # Track when the trait changes to compute the cutoff for the new block
    $2 != current_trait {
        current_trait = $2
        count = 0
        cutoff = int(trait_counts[current_trait] * 0.10)
        if (cutoff < 1) cutoff = 1
    }
    
    # Stream and print the top rows
    ++count <= cutoff { print $0 }
' <(cat "$INPUT") "$INPUT" > "$OUTPUT"
