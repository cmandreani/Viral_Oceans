import cobra
from cobra import Model, Reaction, Metabolite
from cobra.sampling.optgp import OptGPSampler
from cobra.flux_analysis import flux_variability_analysis

import pandas as pd

# Python 3.12.8
print(f"cobrapy version: {cobra.__version__}")

# this is iSO595v7 modified to interact with environmental pool by Régimbeau et al, see DOI: 10.1126/sciadv.adq3593 
model = cobra.io.read_sbml_model('proc_orig_cake.xml') 
print("Reactions:", len(model.reactions))
print("Compartments:",  set(model.compartments))

#### Dictionary of metabolites

f6p_c = model.metabolites.get_by_id('D_Fructose_6_phosphate[c]')
f6p_B_c = model.metabolites.get_by_id('beta_D_Fructose_6_phosphate[c]')
g6p_c = model.metabolites.get_by_id('D_Glucose_6_phosphate[c]')
g6p_B_c = model.metabolites.get_by_id('beta_D_Glucose_6_phosphate[c]')
g6p_A_c = model.metabolites.get_by_id('alpha_D_Glucose_6_phosphate[c]')

#Note: if met doesn't exist, use
#Metabolite(id='beta_D_Glucose_6_phosphate[c]', name='beta-D-Glucose 6-phosphate', compartment='c')

#### Correct rxns related to AMG talC

R04780 = model.reactions.get_by_id('R04780')
#D-Fructose 1,6-bisphosphate + H2O --> beta-D-Fructose 6-phosphate + Orthophosphate
#instead of D-Fructose 6-phosphate (this is already in R00762)
R04780.subtract_metabolites({f6p_c: 1.0})
R04780.add_metabolites({f6p_B_c: 1.0})

R02736 = model.reactions.get_by_id('R02736')
#beta-D-Glucose 6-phosphate + NADP+ <=> D-Glucono-1,5-lactone 6-phosphate + NADPH + H+
#instead of D-Glucose 6-phosphate (this is already in R00835)
R02736.subtract_metabolites({g6p_c: -1.0})
R02736.add_metabolites({g6p_B_c: -1.0})

R02739 = model.reactions.get_by_id('R02739')
#alpha_D_Glucose_6_phosphate[c] == D_Glucose_6_phosphate[c]
R02739.subtract_metabolites({g6p_A_c: -1.0})
R02739.add_metabolites({g6p_c: -1.0})

R02740 = model.reactions.get_by_id('R02740')
#alpha_D_Glucose_6_phosphate[c] == D_Glucose_6_phosphate[c]
R02740.subtract_metabolites({g6p_A_c: -1.0})
R02740.add_metabolites({g6p_c: -1.0})

#### Delete duplicated rxns

R01070 = model.reactions.get_by_id('R01070')
#beta-D-Fructose 1,6-bisphosphate <=> Glycerone phosphate + D-Glyceraldehyde 3-phosphate
#FBP is symetric, there is no beta anomer
model.remove_reactions([R01070])

R00959 = model.reactions.get_by_id('R00959')
#D-Glucose 1-phosphate <=> alpha-D-Glucose 6-phosphate
#but alpha_D_Glucose_6_phosphate[c] == D_Glucose_6_phosphate[c]
#and D_Glucose_1_phosphate[c] <=> D_Glucose_6_phosphate[c] is already in R08639
model.remove_reactions([R00959])

#### Modify duplicated met, note that this was included for PIPE and LEAK

dodec = model.metabolites.get_by_id('Dodecanoyl_[acyl_carrier_protein][c]')
dodec_ok = model.metabolites.get_by_id('Dodecanoyl_acyl_carrier_protein[c]')

R04724 = model.reactions.get_by_id('R04724')
R04724.subtract_metabolites({dodec: -1.0})
R04724.add_metabolites({dodec_ok: -1.0})

R11671 = model.reactions.get_by_id('R11671')
R11671.subtract_metabolites({dodec: 1.0})
R11671.add_metabolites({dodec_ok: 1.0})

#### Comments

#Note that R10221 and R01514 are not reversible according to ModelSEED but if modified, biomass production is unfeasible
#Thus, we keep the ones in original model

print(len(model.reactions)) #1000

#Download model
cobra.io.write_sbml_model(model, "MED4-env-mod.xml")


#### Virocells P-HM2

# considering that optimal flux of steps directly involved in carbon fixation is 4.7:
# bounds are set to 3.76, 2.35, 1.88, 1.41, and 0.94 for blocking 20%, 50%, 60%, 70%, and 80%, respectively.

for flux, block in [(3.76, 20), (2.35, 50), (1.88, 60), (1.41, 70), (0.94, 80)]:

    model_toy = model.copy()

    # Dictionary of metabolites

    s7p_c = model_toy.metabolites.get_by_id('Sedoheptulose_7_phosphate[c]') #C05382
    gap_c = model_toy.metabolites.get_by_id('D_Glyceraldehyde_3_phosphate[c]') #C00118
    e4p_c = model_toy.metabolites.get_by_id('D_Erythrose_4_phosphate[c]') #C00279
    f6p_B_c = model_toy.metabolites.get_by_id('beta_D_Fructose_6_phosphate[c]')
    g6p_B_c = model_toy.metabolites.get_by_id('beta_D_Glucose_6_phosphate[c]')


    # Add rxn encoded by AMG talC

    R08575 = Reaction(id='R08575')
    R08575.name = 'transaldolase TalB'
    R08575.subsystem = 'map00030:Pentose phosphate pathway'
    R08575.lower_bound = -1000 #reversible according to ModelSEED, but one-way in Thompson et al
    R08575.upper_bound = 1000

    # R01827 produces beta-D-Fructose 6-phosphate (C05345), but in model it is defined with D-Fructose 6-phosphate (C00085)
    # so we add the beta form here, but consider that hereby R08575 and R01827 have inverted IDs according to KEGG.

    R08575.add_metabolites({
        s7p_c: -1.0,  # consumed (stoichiometry -1)
        gap_c: -1.0,
        e4p_c: 1.0,  # produced (stoichiometry 1)
        f6p_B_c: 1.0
    })

    # Add rxns related to AMG talC

    R00771 = Reaction(id='R00771') #consider that hereby R00771 and R03321 have inverted IDs according to KEGG
    R00771.name = 'glucose-6-phosphate isomerase pgi'
    R00771.subsystem = 'map00030:Pentose phosphate pathway'
    R00771.lower_bound = -1000 #reversible according to ModelSEED
    R00771.upper_bound = 1000

    R00771.add_metabolites({
        g6p_B_c: -1.0,
        f6p_B_c: 1.0
    })

    # Constrain rxns blocked by viral CP12

    R01523 = model_toy.reactions.get_by_id('R01523')
    #ATP[c] + D_Ribulose_5_phosphate[c] <=> ADP[c] + D_Ribulose_1_5_bisphosphate[c]
    R01523.lower_bound = 0 #not reversible according to ModelSEED
    R01523.upper_bound = flux

    R01063 = model_toy.reactions.get_by_id('R01063')
    #D_Glyceraldehyde_3_phosphate[c] + NADP[c] + Orthophosphate[c] <-- 3_Phospho_D_glyceroyl_phosphate[c] + H[c] + NADPH[c]
    R01063.lower_bound = -flux
    R01063.upper_bound = 0 #not reversible according to ModelSEED

    R01061 = model_toy.reactions.get_by_id('R01061')
    #D_Glyceraldehyde_3_phosphate[c] + NAD[c] + Orthophosphate[c] <=> 3_Phospho_D_glyceroyl_phosphate[c] + H[c] + NADH[c]
    R01061.lower_bound = -flux
    R01061.upper_bound = 0 #not reversible according to ModelSEED

    #### Build model

    toy_1 = [R08575,R00771]
    model_toy.add_reactions(toy_1)
    print(len(model_toy.reactions))

    # Download model

    cobra.io.write_sbml_model(model_toy, f"V-PHM2_b{block}-env.xml")
