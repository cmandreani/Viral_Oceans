import cobra
from cobra import Model, Reaction, Metabolite
import pandas as pd

model_files = {
    '01_networks/WT-proc_orig_cake-mod_15OCT26.xml': 'WT',
    '01_networks/V-PHM2_b80-env_15OCT26.xml': 'V-PHM2_b80',
    '01_networks/V-PHM2_b70-env_15OCT26.xml': 'V-PHM2_b70',
    '01_networks/V-PHM2_b60-env_15OCT26.xml': 'V-PHM2_b60',
    '01_networks/V-PHM2_b50-env_15OCT26.xml': 'V-PHM2_b50',
    '01_networks/V-PHM2_b20-env_15OCT26.xml': 'V-PHM2_b20'
}


#### Pipe and leak internal metabolites to assess consumption and production

all_c_mets = pd.read_csv('artificially-piped_15OCT26.csv', header=None)[0].dropna().tolist()

#1. Load model
#2. Get metabolite in cytosol/periplasm compartment
#3. Create metabolite in extracellular compartment
#4. Create fake transport reaction leaking to the environment
#5. Create fake exchange reaction
#6. Add new exchange reactions
#7. Download model

total = len(all_c_mets)
  
for i, met_id in enumerate(all_c_mets):
    print(f"\n ---- Initializing {met_id} ------- \n")
    
    for model_file, model_name in model_files.items():
        
        model = cobra.io.read_sbml_model(model_file)
        print(f" >>>> Processing {model_name} with {len(model.reactions)} input reactions:")

        cpd_c = model.metabolites.get_by_id(f'{met_id}[c]')
        met_id_ok = met_id.replace('[', '').replace(']', '')
        cpd_e = Metabolite(id=f'{met_id_ok}_e', name=f'Environmental {met_id_ok}', compartment='e') 
        
        rxn_PIPE = Reaction(id=f'PIPE_{met_id_ok}')        
        print(f"   >> Creating fake transport reaction interacting with the environment: {rxn_PIPE.id}")
        rxn_PIPE.add_metabolites({cpd_c: -1.0, cpd_e: 1.0})
        rxn_PIPE.lower_bound = -1000
        rxn_PIPE.upper_bound = 1000
        rxn_PIPE.name = f'{met_id_ok} fake transport interacting with the environment'
    
        rxn_LEAK = Reaction(id=f'LEAK_{met_id_ok}')
        print(f"   >> Creating fake exchange reaction for measuring internal flux: {rxn_LEAK.id}")
        rxn_LEAK.add_metabolites({cpd_e: -1.0})
        rxn_LEAK.lower_bound = -1000
        rxn_LEAK.upper_bound = 1000
        rxn_LEAK.name = f'{met_id_ok} fake exchange for measuring internal flux'
        
        new_rxns = [rxn_PIPE, rxn_LEAK]
        model.add_reactions(new_rxns) 
        
        print(f"   >> The following reactions were added, new model size: {len(model.reactions)} reactions") 
        print(f"      {rxn_PIPE.id}: {rxn_PIPE.reaction}")
        print(f"      {rxn_LEAK.id}: {rxn_LEAK.reaction}")
        
        cobra.io.write_sbml_model(model, f'01_networks/artificial_leaks/{model_name}-{met_id_ok}-15OCT26.xml')
        
        print(f"   >> New model downloaded, process for {model_name} completed ! \n")
    print(f"  >>> All models twiked for {met_id_ok}")
    print(f"      {i+1} of {total} endometabolites processed, {total - (i+1)} to go ! \n")
print("The end c:")


#### Special case: create exchange (when transport already exists)

exc_e_mets = ['7_Aminomethyl_7_carbaguanine']

for met_id in exc_e_mets:
    print(f"\n ---- Initializing {met_id} ------- \n")
    
    for model_file, model_name in model_files.items():
        
        model = cobra.io.read_sbml_model(model_file)
        print(f" >>>> Processing {model_name} with {len(model.reactions)} input reactions:")

        cpd_e = model.metabolites.get_by_id(f'{met_id}[e]')
        
        rxn_LEAK = Reaction(id=f'LEAK_{met_id}')
        print(f"   >> Creating fake exchange reaction for measuring internal flux: {rxn_LEAK.id}")
        rxn_LEAK.add_metabolites({cpd_e: -1.0})
        rxn_LEAK.lower_bound = -1000
        rxn_LEAK.upper_bound = 1000
        rxn_LEAK.name = f'{met_id} fake exchange for measuring internal flux'
        
        new_rxns = [rxn_LEAK]
        model.add_reactions(new_rxns) 
        
        print(f"   >> The following reaction was added, new model size: {len(model.reactions)} reactions") 
        print(f"      {rxn_LEAK.id}: {rxn_LEAK.reaction}")
        
        cobra.io.write_sbml_model(model, f'01_networks/artificial_leaks/{model_name}-{met_id}-15OCT26.xml')
        
        print(f"   >> New model downloaded, process for {model_name} completed ! \n")
    
    print(f"  >>> All models twiked for {met_id}")
    
print("The end c:")


#### Convert existing unidirectional exchanges to reversible ones

all_e_rxns = list(pd.read_csv('unidirect-exchanges_15OCT26.csv', header=None).dropna().itertuples(index=False, name=None))

#1. Load model
#2. Get transport reaction from [c] to [e] compartments
#3. Modify directionality of exchange reaction
#4. Download model

total = len(all_e_rxns)
  
for i, (met_id, rxn_id) in enumerate(all_e_rxns):
    print(f"\n ---- Initializing {rxn_id} ------- \n")
    
    for model_file, model_name in model_files.items():
        
        model = cobra.io.read_sbml_model(model_file)
        print(f" >>>> Processing {model_name} with {len(model.reactions)} input reactions:")
        exch_rxn = model.reactions.get_by_id(rxn_id)
        print(f"  >>> Modifying reversibility of existing exchange")
        print(f"   >> From:")
        print(f"    - lb: {exch_rxn.lower_bound}")
        print(f"    - ub: {exch_rxn.upper_bound}")
        exch_rxn.lower_bound = -1000
        exch_rxn.upper_bound = 1000
        print(f"   >> To:")
        print(f"    - lb: {exch_rxn.lower_bound}")
        print(f"    - ub: {exch_rxn.upper_bound}")

        cobra.io.write_sbml_model(model, f'01_networks/artificial_leaks/{model_name}-{met_id}-15OCT26.xml')
        
        print(f"   >> New model downloaded, process for {model_name} completed ! \n")
    
    print(f"  >>> All models twiked for {rxn_id}")
    print(f"      {i+1} of {total} endometabolites processed, {total - (i+1)} to go ! \n")

print("The end c:")
