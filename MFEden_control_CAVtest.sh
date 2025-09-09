#!/usr/bin/env bash
source ~/.zshrc
conda activate ViennaRNA

# This is the final working version of this shell script that was used to generate the train data

## MFEden calculations ##
# Generation of control files for MFEden calculations
# To calculate the mean MFEden of sequences with a given GC%, MFE of shuffled RNA sequences for sequence lengths ranging from 50nt to 600nt (in 50nt intervals) and GC% of 20%, 30%, 40%, 50%, 60%, 70% and 80% is calculated


# Part 1: Generate shuffled control RNAs of given GC% and calculate MFE
for gc in 20 30 40 50 60 70 80; do
    echo "Running for GC content: $gc%"

    output_file="MFE_control_gc_CAVtest_${gc}.tab"
    echo -ne "Length" > $output_file
    for i in $(seq 1 100); do echo -ne "\t$i" >> $output_file; done
    echo "" >> $output_file

    generate_sequence_and_calculate_mfe() {
        length=$1
        gc_percentage=$2
        gc_count=$((length * gc_percentage / 100))
        au_count=$((length - gc_count))
        G=$((gc_count / 2))
        C=$((gc_count - G))
        A=$((au_count / 2))
        U=$((au_count - A))

        sequence=""
        sequence+=$(printf "G%.0s" $(seq 1 $G))
        sequence+=$(printf "C%.0s" $(seq 1 $C))
        sequence+=$(printf "A%.0s" $(seq 1 $A))
        sequence+=$(printf "U%.0s" $(seq 1 $U))
        shuffled_sequence=$(echo "$sequence" | fold -w1 | shuf | tr -d '\n')
        shuffled_sequence=${shuffled_sequence:0:$length}

        temp_file=$(mktemp)
        echo $shuffled_sequence > $temp_file
        mfe=$(RNAfold --noLP --noPS --salt=0.1 < $temp_file | grep '(' | awk '{print $NF}' | tr -d '()')
        rm $temp_file
        echo $mfe
    }

    for length in $(seq 50 50 1000); do
        echo -n "$length" >> $output_file
        for i in {1..100}; do
            mfe=$(generate_sequence_and_calculate_mfe $length $gc)
            echo -ne "\t$mfe" >> $output_file
        done
        echo "" >> $output_file
    done
done

## Calculation of MFEref ##
# In order to calculate the MFEden for the shuffled control RNAs, shuffled RNA sequences with equimolar ratios of each nucleotide for RNA sequence lengths as used above (100-2500nt) must be calculated. These calculations generate the MFEref for input into MFEden calculations.

# Part 2: Generate MFEref values from shuffled RNA sequences with equimolar nucleotide ratios
generate_shuffled_sequence() {
    local length=$1
    base_count=$((length / 4))
    remainder=$((length % 4))

    A=$base_count
    U=$base_count
    C=$base_count
    G=$base_count

    for i in $(seq 1 $remainder); do
        case $((RANDOM % 4)) in
            0) A=$((A + 1)) ;;
            1) U=$((U + 1)) ;;
            2) C=$((C + 1)) ;;
            3) G=$((G + 1)) ;;
        esac
    done

    sequence=""
    sequence+=$(printf "A%.0s" $(seq 1 $A))
    sequence+=$(printf "U%.0s" $(seq 1 $U))
    sequence+=$(printf "C%.0s" $(seq 1 $C))
    sequence+=$(printf "G%.0s" $(seq 1 $G))

    echo "$sequence" | fold -w1 | shuf | tr -d '\n'
}

output_file="MFE_ref_CAVtest.tab"
echo -ne "Length" > $output_file
for i in $(seq 1 100); do echo -ne "\tMFE_$i" >> $output_file; done
echo -e "\tMean" >> $output_file

for length in $(seq 50 50 1000); do
    echo -n "$length" >> $output_file
    mfes=()
    for i in $(seq 1 100); do
        shuffled_sequence=$(generate_shuffled_sequence $length)
        temp_file=$(mktemp)
        echo "$shuffled_sequence" > $temp_file
        mfe=$(RNAfold --noLP --noPS --salt=0.1 < $temp_file | grep '(' | awk '{print $NF}' | tr -d '()')
        rm $temp_file
        echo -n -e "\t$mfe" >> $output_file
        mfes+=($mfe)
    done

    sum=0
    for val in "${mfes[@]}"; do
        sum=$(echo "$sum + $val" | bc)
    done
    mean=$(echo "scale=2; $sum / 100" | bc)

    echo -e "\t$mean" >> $output_file
done

# Part 3: Calculate MFEden for control RNA sequences for each GC content
for gc in 20 30 40 50 60 70 80; do
    echo "Calculating MFEden for GC content: $gc%"

    # Define the MFE control file and the MFE ref file
    control_file="MFE_control_gc_CAVtest_${gc}.tab"
    ref_file="MFE_ref_CAVtest.tab"
    output_file="MFEden_gc_CAVtest_${gc}.tab"

    # Extract mean MFE from the reference file
    declare -A mean_mfe_ref
    while read -r line; do
        # Skip header lines
        if [[ "$line" =~ ^Length ]]; then continue; fi
        length=$(echo "$line" | cut -f1)
        mean_mfe=$(echo "$line" | awk '{print $NF}')
        mean_mfe_ref[$length]=$mean_mfe
    done < "$ref_file"

    # Prepare the output file
    echo -ne "Length" > $output_file
    for i in $(seq 1 100); do
        echo -ne "\tMFE_$i" >> $output_file
    done
    echo -e "\tMean_MFEden" >> $output_file

    # Process the MFE control file for the given GC percentage
    while read -r line; do
        # Skip header lines
        if [[ "$line" =~ ^Length ]]; then continue; fi

        length=$(echo "$line" | cut -f1)
        mfes=($(echo "$line" | cut -f2-))

        # Get the mean MFE from the reference file for the given length
        mean_mfe_ref_for_length=${mean_mfe_ref[$length]}

        # Add Length at the beginning of the output line
        echo -n -e "$length" >> $output_file

        # Initialize variables to store the sum of MFEden values
        sum_mfe_den=0
        mfe_den_values=()

        # Debug info
        echo "Length: $length, Ref MFE: $mean_mfe_ref_for_length, MFE count: ${#mfes[@]}" >&2

        # Calculate MFEden for each MFE value
        for mfe_control in "${mfes[@]}"; do
            mfe_den=$(echo "scale=6; 100 * ($mfe_control - $mean_mfe_ref_for_length) / ($length - 8)" | bc)
            mfe_den_values+=($mfe_den)
            sum_mfe_den=$(echo "$sum_mfe_den + $mfe_den" | bc)
            echo -n -e "\t$mfe_den" >> $output_file
        done

        # Calculate the mean MFEden for this length
        if [[ ${#mfe_den_values[@]} -gt 0 ]]; then
            mean_mfe_den=$(echo "scale=6; $sum_mfe_den / ${#mfe_den_values[@]}" | bc)
        else
            mean_mfe_den="NA"
            echo "Warning: No MFEden values calculated for length $length" >&2
        fi

        # Append the mean MFEden to the end of the line
        echo -e "\t$mean_mfe_den" >> $output_file
    done < "$control_file"

    echo "MFEden values have been written to $output_file"
done

# Part 4: Run R script to generate polynomial model
# This script generates an RDS file of the polynomial model that allows the execution of expected_MFEden.R interactively for any given GC, generating the expected MFEden value
# Rscript R_traindata_CAV.R
