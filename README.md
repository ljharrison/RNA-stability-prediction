# RNA stability prediction pipeline

## Description
To predict the stability of enhancer RNAs (eRNAs), and infer the impact of disease-associated mutations within eRNAs on stability, I propose a model for predicting expected minimum free energy density (MFEden) based on RNA GC-content. This model enables the prediction of whether an RNA is more or less stable than expected based on GC content. For example usage of this model, please see our recent [pre-print](https://doi.org/10.1101/2025.09.09.675029).

## Packages and installation
- [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) – for RNA structure prediction (`RNAfold` version 2.7).
    - **Python version compatibility**: 3.8-3.12
    - Install via `conda install -c bioconda viennarna`

## Usage
This workflow currently consists of one shell script and two R scripts: `MFEden_control.sh` which generates control files for MFEden calculations; `R_traindata_CAV.R` which trains a polynomial regression model for prediction of MFEden values based on GC-content; `expected_MFEden.R` which utilises the model to output expected MFEden values based on GC-content.

## Minimum free energy density (MFEden) calculations

The MFE density (MFEden) [[1]](#1) metric serves to normalise MFE values by effectively removing the influence of RNA sequence length. While largely independent of length, MFEden is strongly biassed by GC content. 

To predict the contribution of nucleotide composition to RNA stability, we developed a polynomial regression model (`model_poly_all_CAV.rds`) that predicts the expected MFEden based on a given GC content. This model was trained by calculating the MFE of shuffled control RNA sequences spanning a range of lengths (50-1000 nt, in 50 nt increments) and GC percentages (20-80%, in 10% increments). Comparing the observed MFEden of a native RNA to the expected MFEden derived from this model for sequences with the same GC content allows us to assess whether the stability of the native RNA deviates from what would be expected based solely on its base composition. 

A brief summary of the `MFEden_control.sh` script is provided below. This script calls the R script `R_traindata_CAV.R`, which in turn outputs an RDS file containing the polynomial regression model utilised by `expected_MFEden.R`


This script generates training data for an RNA Minimum Free Energy density (MFEden) model. It calculates MFE values for shuffled RNA sequences with varying lengths and GC content. This data is then used by the R script `R_traindata_CAV.R` to build a polynomial regression model that predicts MFEden based on GC content.

The script generates training data for the MFEden polynomial regression model as follows:

1. **MFE Calculation for GC-Specific Controls:**
 Generates shuffled RNA sequences with defined GC content and calculates their MFE values using `RNAfold` for a range of sequence lengths.

    ```bash
    for gc in 20 30 40 50 60 70 80; do
        echo "Running for GC content: $gc%"
        for length in $(seq 50 50 1000); do
            # Generate shuffled sequence with given GC% and length
            # Calculate MFE with RNAfold
            mfe=$(RNAfold ... )
            # ...
        done
    done
    ```
    
    
2.  **MFEref Calculation:** 
Generates shuffled RNA sequences with equimolar nucleotide ratios (A, U, C, G) for sequence lengths as used in Part 1 and calculates MFE values. These calculations generate the MFEref values that serve as a baseline for MFEden calculation.

    ```bash
    generate_shuffled_sequence() {
      # Generate shuffled sequence with equimolar nucleotide ratios
    }

    for length in $(seq 50 50 1000); do
       shuffled_sequence=$(generate_shuffled_sequence $length)
       # Calculate MFE with RNAfold
       mfe=$(RNAfold ... )
       # ...
    done
    ```
3.  **MFEden Calculation:** 
Calculates MFEden values using the MFE values from Part 1 and the MFEref values from Part 2.  

The *MFE* of a given RNA sequence with a nucleotide length (*L*) is normalised by calculating the MFEden using the following formula [[1]](#1):

**MFEden** = 100 × ( *MFE* − *MFEref<sub>L</sub>* ) / ( *L* − *L₀* )

Where *MFEref<sub>L</sub>* is the expected MFE for an RNA sequence of *L* nucleotides with equimolar ratios of each nucleotide (A, C, G and U) and *L₀* for MFEs computed by `RNAfold` is empirically equal to 8nt [[1]](#1).


```bash
    for gc in 20 30 40 50 60 70 80; do
      # ...
      while read -r line; do
        # ...
        for mfe_control in "${mfes[@]}"; do
          mfe_den=$(echo "scale=6; 100 * ($mfe_control - $mean_mfe_ref_for_length) / ($length - 8)" | bc)
          # ...
        done
      done < "$control_file"
      # ...
    done
```

4.  **Polynomial Model Generation (R):** 
Executes the R script `R_traindata.R`, which uses the calculated MFEden values to fit a polynomial regression model. Fundamentally, the `lm()` functions fits a quadratic regression model (degree 2 polynomial) to the data, where MFEden is predicted as a function of GC content. 
    ```bash
    Rscript R_traindata_CAV.R
    ```
`R_traindata_CAV.R` generates an RDS file (`model_poly_all_CAV.rds`) containing the trained polynomial regression model. Generation of this model will allow for the interpolation of the expected MFEden of given native input RNA sequences dependent on RNA GC%. Such function is included in `expected_MFEden.R` as follows:

```R
predict_MFEden <- function(gc_percent) {
  specific_GC <- data.frame(GC_content = gc_percent)
  predicted_value <- predict(model_poly_all, newdata = specific_GC)
  return(predicted_value)
}
```
