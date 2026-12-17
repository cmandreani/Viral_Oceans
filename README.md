# Viral metabolic reprogramming impacts global ocean biogeochemistry

**Authors:** Constanza M. Andreani-Gerard, Antoine Régimbeau, Matthew B. Sullivan, Damien Eveillard, Lionel Guidi.

**Contact**: constanza.andreani@imev-mer.fr

**Manuscript DOI:** XXXX (preprint)

**Code DOI:** XXXX (Zenodo, to be added upon acceptance)

If you use this methodology, please cite the manuscript (DOI XXXX) and the archived code (DOI XXXX).

**License:** [MIT](LICENSE)

## Abstract

The Ocean plays a significant role in the global carbon cycle where marine microbes fuel a biological pump that modulates climate. Viruses infect a substantial fraction of them at any moment and are increasingly recognized as key carbon modulators, yet ocean models treat infection as a simple mortality term. This overlooks that infection turns host cells into virocells and their biogeochemical footprint. Here we propagate cellular-scale biology to the Earth-system scale by coupling genome-scale metabolic models of the cyanobacterium \textit{Prochlorococcus MED4}, infected by the cyanophage P-HM2, with an ocean biogeochemical model. We show that viral metabolic reprogramming rewires 6.0±2.4 Gt C yr⁻¹, 8.2±2.8 Gt C yr⁻¹ and 0.7±0.4 Gt C yr⁻¹ at 5 m, 55 m and 105 m depth of dissolved organic carbon (DOC), respectively. Moreover, virocells alter the quality of the chemical pool, broadening uptake toward semi-labile DOC and, in deeper waters, shifting release away from labile DOC toward more recalcitrant fractions. Infection therefore does not merely recycle carbon; it sets its lability and, hence, its fate — a feedback that reshapes the conditions selecting on host and virus alike. This mechanistic link between infection and carbon quality offers a route to resolving the uncertainty around viral contributions to global carbon budgets.

## Pipeline overview

The workflow has seven stages: 

(1) Six GSMs are built: the uninfected MED4 phenotype and five virocell P-HM2 variants under increasing CP12-mediated carbon blockage. They are deposited within this repository, but you can use the script mk_virocells.py to generate them yourself.

(2) Each GSM is perturbed by forcing one of 600+ metabolites at a time to leak into the environment with reversible exchange reactions, generating 3,700+ SBML files. These resources are deposited within this repository in the directory networks/leaks, but you can use the script pipe_and_leak.py to generate them yourself.

(3) The metabolic niche of each model is enumerated as a V-representation defined by (i) the subset of exchange reactions that can interact with Nemo-Pisces and biomass, and (ii) that same subset plus the exchange reaction artificially generated in step (2), referred to as the "auxiliary flux" by that tool (see https://gitlab.univ-nantes.fr/aregimbeau/metabolic-niche for installation).

(4) The V-representation is converted to an H-representation with lrs to compute hypervolumes of (i) and (ii) in parallel.

(5) Regular and auxiliary niches are coupled to Nemo-PISCES via minimo.py (see DOI:10.5281/zenodo.15047395 for installation), projecting growth and metabolite fluxes across the global ocean with a resolution of 1° × 1° × 31 depth layers × 12 months. This step generates about 1 Tb of data.

(6) Ocean-wide projections were plotted applying a pseudo-log transformation on the metabolite fluxes after normalizing them by growth. Given the high-dimensionality of the dataset at this point, we provide as examples "Guanosine" and "Free_fatty_acids" that can be visualized with the Jupyter notebook deposited in metabolites.tar.

(7) Fluxes are extracted monthly for 5 m, 55 m, and 105 m depth in tsv format, converted to Gt C yr⁻¹ and summed per DOC fraction, according to their chemical classification (Tables S3 and S4). The output of this step is provided in Table S5, but you can use the script DOC_allMonths.R to generate it yourself. Consider allocating 256 Gb RAM to do so. 

#### Note on scale and reproducibility

The full pipeline operates on 3,200+ input SBML files, produces 1 Tb of intermediate output and at some point requires up to 256 Gb RAM. No reduced or synthetic dataset is provided, because the analysis is only meaningful when run across the complete ensemble of models and metabolite perturbations; single-model or single-metabolite runs are not representative of the results reported in the manuscript. Reproducing the full workflow therefore requires substantial computational and storage resources, although it is doable with the scripts and datasets hereby deposited.

## 3. Computation of the metabolic niche

3.1 This step creates custom flux files for each individual metabolite.

```bash
template_file="required/flux_3.12_mod_EnvPropag"
data_file="required/all-mets_15OCT26.txt"

mkdir flux_files

# Skip header and process each line
tail -n +2 "$data_file" | while IFS=',' read -r col1 col2; do
    new_file="flux_files/flux_3.12-${col1}-EnvPropag"

    echo "Creating $new_file with: $col2"

    # Copy template and append the new line
    cp "$template_file" "$new_file"
    echo "$col2" >> "$new_file"
done
```

3.2 This step enumerates the vertices describing the solution space of a metabolic network.

```bash
input_dir="networks/leaks"
output_dir1="path/to/outdir_niche/ref_for_minimo"
output_dir2="path/to/outdir_niche/aux_for_minimo"
flux_file1="required/flux_3.12_mod_EnvPropag"

i=0
for model in $input_dir/*.xml; do

        met=$(basename "$model" .xml | cut -d'-' -f2)
        flux_file2="flux_files/flux_3.12-${met}-EnvPropag"

        output_subdir1="${output_dir1}/$(basename "$model" .xml)" 
        output_subdir2="${output_dir2}/$(basename "$model" .xml)" 

        mkdir -p "$output_subdir1"
        mkdir -p "$output_subdir2"

        log_file1="${output_subdir1}/$(basename "$model" .xml)-log.txt"
        log_file2="${output_subdir2}/$(basename "$model" .xml)-log.txt"

        echo ">>>> Start:[$(date '+%Y-%m-%d %H:%M:%S')]"
        echo ">>>> Running compute_niche.py : model=$(basename "$model" .xml)"

        # BASE RUN
        python metabolic-niche-master/compute_niche.py "$model" -d "$output_subdir1" -f "$flux_file1" -o BIOMASS -m 0.0 > "$log_file1" 2>&1

        # AUX METS
        python metabolic-niche-master/compute_niche.py "$model" -d "$output_subdir2" -f "$flux_file2" -o BIOMASS -m 0.0 > "$log_file2" 2>&1

        ((i++))
done
```

3.3 This step plots the hypervolume in 3D (x=NH4, y=PO4, z=biomass).

```bash
python scripts/plot_polytope_volume.py path/to/file/*.ext 0 1 3 -l required/axis_NPB_013.txt -d path/to/plots/
```

## 4. Computation of the convex hull 

This step calculates the volume of the niche.

```bash
input_ref="path/to/outdir_niche/ref_for_minimo"
input_aux="path/to/outdir_niche/aux_for_minimo"

output_ref="path/to/outdir_lrs/ref_for_minimo"
output_aux="path/to/outdir_lrs/aux_for_minimo"

mkdir -p $output_ref
mkdir -p $output_aux

for subdir in $input_ref/*/; do

    run_i=$(basename $subdir)
    echo ">>>> Running lrs : $run_i for BASE RUN"
    lrs ${input_ref}/$run_i/*.ext ${output_ref}/${run_i}.ine

done

for subdir in $input_aux/*/; do

    run_i=$(basename $subdir)
    echo ">>>> Running lrs : $run_i for AUX METS"
    lrs ${input_aux}/$run_i/*.ext ${output_aux}/${run_i}.ine

done
```

## 5. Environmental propagation 

This step connects genome-scale metabolic models with an earth-scale system model.

```bash
ref_dir="path/to/outdir_lrs/ref_for_minimo"
aux_dir="path/to/outdir_lrs/aux_for_minimo"

output_dir="path/to/output_minimo"

for aux_file in $aux_dir/*.ine; do 

        filename=$(basename "$aux_file")
        run_i=$(basename "$aux_file" .ine)
        mkdir -p "${output_dir}/${run_i}"

        echo ">>>> Running minimo.py : $run_i"

        python MiNiMo-master/minimo.py -d "${output_dir}/${run_i}" -a $aux_file MiNiMo-master/test/diad_T.nc $ref_dir/$filename MiNiMo-master/test/flux_proc 37

done
```

## 6. Ocean-wide projections 

6.1 This step normalizes auxiliary fluxes by growth. Rerunning steps (3), (4), and (5) using the GSMs without leaks is required to avoid potential changes in biomass fluxes coming from the artificial perturbations. The user only needs to follow the "BASE RUN" branch in (3) and (4), and unflag -a in step (5). Note that step (6) is not necessary to execute step (7).

```bash
input_dir="path/to/output_minimo"
growth_dir="path/to/output_minimo/growth" # adjust to whatever you name the oudir from the BASE RUN branch

for subdir in $input_dir/*; do

        model=$(basename "$subdir" | cut -d'-' -f1)
        aux_file=$subdir/auxiliary.npy
        growth_file=$growth_dir/${model}-env_15OCT26/growth.npy #use $subdir if you wanna normalize across models within metabolite

        echo "Start:[$(date '+%Y-%m-%d %H:%M:%S')]"
        echo ">>>> Normalizing fluxes for $(basename "$subdir") with"
        echo "   > Growth file    = $growth_file"
        echo "   > Auxiliary file = $aux_file"

        python scripts/npy_normalize.py $aux_file --normalize_with $growth_file --outfile $subdir/aux_normalized_by_growth.npy

        echo "File saved in $subdir/aux_normalized_by_growth.npy"

done
```

6.2 This step applies a pseudo-log transformation that handles near-zero and negative values. Note that example data is provided. By loading files in 02_metabolites.tar into the provided Jupyter notebook, you can explore the effect of infection severity on two different metabolites monthly from surface down to 4000 m depth.

```bash
input_dir="path/to/output_minimo"

for subdir in $input_dir/*; do

        aux_file=$subdir/aux_normalized_by_growth.npy
        python scripts/transform_files.py $aux_file --outfile $subdir/aux_normalized_pseudolog.npy

done
```

## 7. Computing annual DOC

7.1 This step extracts monthly data for three depth layers (5 m, 55 m, 105 m) in tsv format. Note that this step will generate 117,200+ files.

```bash
input_dir="path/to/output_minimo"
outdir="path/to/output_minimo/doc_all_tsv"

total_subdirs=$(ls -d $input_dir/* | wc -l)

depths="0 5 10"
months="0 1 2 3 4 5 6 7 8 9 10 11" 

i=0

for subdir in $input_dir/*; do

        echo "Start:[$(date '+%Y-%m-%d %H:%M:%S')]"

        npy_file=$subdir/auxiliary.npy # these are the raw fluxes, without normalization, independent from step (6)

        mkdir -p $outdir/$(basename "$subdir")

        for month in $months; do

                for depth in $depths; do

                        python scripts/npy_extract_slice.py $npy_file --nc_file MiNiMo-master/test/diad_T.nc --depth $depth --month $month --outfile "$outdir/$(basename "$subdir")-M${month}-D${depth}-raw.tsv" #remember to rename after and delete "15OCT26-" or to modify R script from model-met-month-depth to model-date-met-month-depth

                        #if you don't want to compute the whole ocean, you can provide specific coordinates (check required/geo_coords.csv) with: 
                        #python scripts/npy_extract_slice.py $npy_file --nc_file MiNiMo-master/test/diad_T.nc --geo_coords geo_coords.csv --outfile $input_dir/extracted_values_custom_subset.tsv

                done
        done

        echo "All slices generated for $subdir !"
        ((i++))
        echo "Total npy files processed so far: $i (of $total_subdirs total runs), congrats !"

done
```
7.2 This step splits the metabolic data according to chemical lability, sums all comparable metabolites across models per depth layer, computes biomass transforming from cells/mL (see Visintini et al, 2021, DOI: 10.1002/lol2.10188) to cells per grid of 1° × 1° and a layer of 5 m thick, and ultimately converts molecular fluxes (mmol C gDW⁻¹ h⁻¹) into biogeochemical ones (Gt C yr⁻¹). Refer to "Quantifying consumed and produced DOC" in the Methods section of our manuscript for further details.

```bash
export R_LIBS_USER="path/to/envs/R/lib"
#mkdir -p $R_LIBS_USER #this directory may already exists, if not uncomment this line

Rscript -e "install.packages(c('tidyr', 'dplyr', 'vegan'), repos='https://cloud.r-project.org')"
Rscript -e "
  if (!require('tidyr') || !require('dplyr') || !require('vegan')) {
    stop('Some packages failed to install!')
  } else {
    cat('All packages installed successfully!\n')
  }
"

echo ">>>> Now running R script for computing DOC sums and hotspots on all metabolites"
echo ">>>> Start:[$(date '+%Y-%m-%d %H:%M:%S')]"
Rscript --vanilla DOC_allMonths.R
```
