# Viral metabolic reprogramming impacts global ocean biogeochemistry

**Authors:** Constanza M. Andreani-Gerard, Antoine Régimbeau, Matthew B. Sullivan, Damien Eveillard, Lionel Guidi.

**Contact**: constanza.andreani@imev-mer.fr

**Manuscript DOI:** XXXX (to be added upon acceptance)
**Code DOI:** XXXX (Zenodo, to be added upon acceptance)

If you use this methodology, please cite the manuscript (DOI XXXX) and the archived code (DOI XXXX).

**License:** [MIT](LICENSE) (or whatever you choose)

## Abstract

The Ocean plays a significant role in the global carbon cycle where marine microbes fuel a biological pump that modulates climate. Viruses infect a substantial fraction of them at any moment and are increasingly recognized as key carbon modulators, yet ocean models treat infection as a simple mortality term. This overlooks that infection turns host cells into virocells and their biogeochemical footprint. Here we propagate cellular-scale biology to the Earth-system scale by coupling genome-scale metabolic models of the cyanobacterium \textit{Prochlorococcus MED4}, infected by the cyanophage P-HM2, with an ocean biogeochemical model. We show that viral metabolic reprogramming rewires 6.0±2.4 Gt C yr⁻¹, 8.2±2.8 Gt C yr⁻¹ and 0.7±0.4 Gt C yr⁻¹ at 5 m, 55 m and 105 m depth of dissolved organic carbon (DOC), respectively. Moreover, virocells alter the quality of the chemical pool, broadening uptake toward semi-labile DOC and, in deeper waters, shifting release away from labile DOC toward more recalcitrant fractions. Infection therefore does not merely recycle carbon; it sets its lability and, hence, its fate---a feedback that reshapes the conditions selecting on host and virus alike. This mechanistic link between infection and carbon quality offers a route to resolving the uncertainty around viral contributions to global carbon budgets.

## Pipeline overview

The workflow has seven stages: 
(1) Six GSMs are built: the uninfected MED4 phenotype and five virocell P-HM2 variants under increasing CP12-mediated carbon blockage. They are deposited within this repository in the directory 01_networks, but you can use the script mk_virocells.py to generate them yourself.
(2) Each GSM is perturbed by forcing one of +600 metabolites at a time to leak into the environment with reversible exchange reactions, generating 3,700+ SBML files. These resources are deposited within this repository in the directory 01_networks/leaks, but you can use the script pipe_and_leak.py to generate them yourself.
(3) The metabolic niche of each model is enumerated as a V-representation defined by (i) the subset of exchange reactions that can interact with Nemo-Pisces and biomass, and (ii) that same subset plus the exchange reaction artificially generated in step (2), referred to as the "auxiliary flux" by that tool (see https://gitlab.univ-nantes.fr/aregimbeau/metabolic-niche for installation).
(4) The V-representation is converted to an H-representation with lrs to compute hypervolumes of (i) and (ii) in parallel.
(5) Regular and auxiliary niches are coupled to Nemo-PISCES via minimo.py (see DOI:10.5281/zenodo.15047395 for installation), projecting growth and metabolite fluxes across the global ocean with a resolution of 1° × 1° × 31 depth layers × 12 months. This step generates about 1 Tb of data.
(6) Ocean-wide projections were plotted applying a pseudo-log transformation on the metabolite fluxes after normalizing them by growth. Given the high-dimensionality of the dataset at this point, we provide as examples "Guanosine" and "Free_fatty_acids" that can be visualized with the Jupyter notebook deposited in 02_metabolites.tar
(7) Fluxes are extracted monthly for 5 m, 55 m, and 105 m depth in tsv format, converted to Gt C yr⁻¹ and summed per DOC fraction, according to their chemical classification (Tables S3 and S4). The output of this step is provided in Table S5, but you can use the script DOC_allMonths.R to generate it yourself. Consider allocating 256 Gb RAM to do so. 

### Note on scale and reproducibility

The full pipeline operates on 3,200+ input SBML files, produces 1 Tb of intermediate output and at some point requires up to 256 Gb RAM. No reduced or synthetic dataset is provided, because the analysis is only meaningful when run across the complete ensemble of models and metabolite perturbations; single-model or single-metabolite runs are not representative of the results reported in the manuscript. Reproducing the full workflow therefore requires substantial computational and storage resources, although it is doable with the scripts and datasets hereby deposited.

## Computation of the metabolic niche (step 3)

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
input_dir="01_networks/leaks"
output_dir="path/to/outdir_niche"
flux_file="required/flux_3.12_mod_EnvPropag"

for model in $input_dir/*.xml; do
    for rxns in $flux_file; do
        output_subdir="${output_dir}/$(basename "$model" .xml)"
        mkdir -p "$output_subdir"
        python metabolic-niche-master/compute_niche.py "$model" -d "$output_subdir" -f "$rxns" -o BIOMASS -m 0.0
    done
done
```

## 4. Computation of the convex hull (step 4)

This step calculates the volume of the niche.

```bash
input_dir="path/to/outdir_niche"
```

## 5. Environmental propagation (step 5)

This step connects genome-scale metabolic models with an earth-scale system model.

```bash
input_dir="path/to/outdir_niche"
```

