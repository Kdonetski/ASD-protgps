# %% Notebook cell 1
#This notebook is mostly a duplicate of the provided Predict.ipynb linked in the ProtGPS github repository.

# %% Notebook cell 2
#PROTGPS_PARENT_DIR = "/path/to/protgps" # point to the protgps local repo
PROTGPS_PARENT_DIR = "/path/to/protgps"

# %% Notebook cell 3
import sys
import os
sys.path.insert(0, PROTGPS_PARENT_DIR)
from argparse import Namespace
import pickle
from tqdm import tqdm
import pandas as pd
import torch 
from protgps.utils.registry import get_object
from protgps.utils.loading import get_object

# %% Notebook cell 4
device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

# %% Notebook cell 5
COMPARTMENT_CLASSES = [
    "nuclear_speckle",
    "p-body",
    "pml-bdoy",
    "post_synaptic_density",
    "stress_granule",
    "chromosome",
    "nucleolus",
    "nuclear_pore_complex",
    "cajal_body",
    "rna_granule",
    "cell_junction",
    "transcriptional"
]

def load_model(snargs):
    """
    Loads classifier model from args file
    """
    modelpath = snargs.model_path
    model = get_object(snargs.lightning_name, "lightning")(snargs)
    model = model.load_from_checkpoint(
        checkpoint_path = modelpath,
        strict=not snargs.relax_checkpoint_matching,
        **{"args": snargs},
    )
    return model

@torch.no_grad()
def predict_condensates(model, sequences, batch_size=1, round=True):
    scores = []
    for i in tqdm(range(0, len(sequences), batch_size), ncols=100):
        batch = sequences[ i : (i + batch_size)]
        out = model.model({"x": batch})    
        s = torch.sigmoid(out['logit']).to("cpu")
        scores.append(s)
    scores = torch.vstack(scores)
    if round:
        scores = torch.round(scores, decimals=3)
    return scores

# %% Notebook cell 6
import argparse

# %% Notebook cell 7
args = Namespace(**pickle.load(open(os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729.args'),'rb'))) # assumes args file has been extracted in checkpoints/protgps
torch.serialization.add_safe_globals([argparse.Namespace])

# /path/to/protgps/checkpoints/protgps/checkpoints/protgps
# prepended checkpoints/protgps/

args.model_path = os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729epoch=26.ckpt') # assumes checkpoint has been extracted in checkpoints/protgps
#args.pretrained_hub_dir = "/path/to/protgps/esm_models/esm2" # should point to folder with ESM2 facebookresearch_esm_main directory
args.pretrained_hub_dir = "/path/to/protgps/esm_models/esm2" 
#it's making esm_models/esm2 folders i think?
model = load_model(args)
model.eval()
model = model.to(device)

# %% Notebook cell 8
# The working directory is inherited from the terminal.

# %% Notebook cell 9
sequences = [
    # UniProt O15116
    "MNYMPGTASLIEDIDKKHLVLLRDGRTLIGFLRSIDQFANLVLHQTVERIHVGKKYGDIPRGIFVVRGENVVLLGEIDLEKESDTPLQQVSIEEILEEQRVEQQTKLEAEKLKVQALKDRGLSIPRADTLDEY", 
    # Uniprot P38432
    "MAASETVRLRLQFDYPPPATPHCTAFWLLVDLNRCRVVTDLISLIRQRFGFSSGAFLGLYLEGGLLPPAESARLVRDNDCLRVKLEERGVAENSVVISNGDINLSLRKAKKRAFQLEEGEETEPDCKYSKKHWKSRENNNNNEKVLDLEPKAVTDQTVSKKNKRKNKATCGTVGDDNEEAKRKSPKKKEKCEYKKKAKNPKSPKVQAVKDWANQRCSSPKGSARNSLVKAKRKGSVSVCSKESPSSSSESESCDESISDGPSKVTLEARNSSEKLPTELSKEEPSTKNTTADKLAIKLGFSLTPSKGKTSGTTSSSSDSSAESDDQCLMSSSTPECAAGFLKTVGLFAGRGRPGPGLSSQTAGAAGWRRSGSNGGGQAPGASPSVSLPASLGRGWGREENLFSWKGAKGRGMRGRGRGRGHPVSCVVNRSTDNQRQQQLNDVVKNSSTIIQNPVETPKKDYSLLPLLAAAPQVGEKIAFKLLELTSSYSPDVSDYKEGRILSHNPETQQVDIEILSSLPALREPGKFDLVYHNENGAEVVEYAVTQESKITVFWKELIDPRLIIESPSNTSSTEPA" 
]

# %% Notebook cell 10
scores = predict_condensates(model, sequences, batch_size=1)

# %% Notebook cell 11
data = {"sequences": sequences}
for j,condensate in enumerate(COMPARTMENT_CLASSES):
    data[f"{condensate.upper()}_Score"] = scores[:, j].tolist()

# %% Notebook cell 12
pd.DataFrame(data)

# %% Notebook cell 13


# %% Notebook cell 14


