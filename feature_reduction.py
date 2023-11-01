import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from rdkit import Chem
from rdkit.Chem.MolStandardize.rdMolStandardize import LargestFragmentChooser
from rdkit.Chem import AllChem, DataStructs, PandasTools, Fragments, rdMolDescriptors, Descriptors
# Silence non-critical RDKit warnings to minimize unnecessary outputs
from rdkit import RDLogger
lg = RDLogger.logger()
lg.setLevel(RDLogger.CRITICAL)
import plotly.express as px
#import molplotly
from sklearn.manifold import TSNE ## calculates t-SNE
from sklearn.decomposition import PCA
from umap import UMAP

def get_largest_fragment_from_smiles(s: str):
    mol = Chem.MolFromSmiles(s)
    if mol:
        clean_mol = LargestFragmentChooser().choose(mol)
        return Chem.MolToSmiles(clean_mol)
    return None

def compute_ecfp_descriptors(smiles_list):
    """ Computes ecfp descriptors """

    keep_idx = []
    descriptors = []
    for i, smiles in enumerate(smiles_list):
        ecfp = _compute_single_ecfp_descriptor(smiles)
        if ecfp is not None:
            keep_idx.append(i)
            descriptors.append(ecfp)

    return np.vstack(descriptors), keep_idx

def _compute_single_ecfp_descriptor(smiles: str):
    try:
        mol = Chem.MolFromSmiles(smiles)
    except Exception as E:
        return None

    if mol:
        fp = Chem.AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
        return np.array(fp)

    return None

#def compute_tsne(smiles_list, ncomp=2, random_state=42):
#    ecfp_descriptors, keep_idx = compute_ecfp_descriptors(smiles_list)
#    tsne = TSNE(n_components=ncomp, random_state=random_state)
#    X_tsne = tsne.fit_transform(ecfp_descriptors) 
#    return X_tsne

def compute_feature_reduction(smiles_list, method='pca', ncomp=2, random_state=42):
    ecfp_descriptors, keep_idx = compute_ecfp_descriptors(smiles_list)
    if method == 'pca':
        pca = PCA(n_components=ncomp, random_state=random_state)
        pca.fit(ecfp_descriptors)
        X_red = pca.transform(ecfp_descriptors)
    elif method =='tsne':
        tsne = TSNE(n_components=ncomp, random_state=random_state)
        X_red = tsne.fit_transform(ecfp_descriptors) 
    if method == 'umap':
        umap = UMAP(n_components=ncomp, random_state=random_state)
        umap.fit(ecfp_descriptors)
        X_red = umap.transform(ecfp_descriptors)
    return X_red
