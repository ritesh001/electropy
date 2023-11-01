from rdkit import Chem
from rdkit.Chem import AllChem, PandasTools, DataStructs, Fragments, rdMolDescriptors
from electropy.ifg import identify_functional_groups ## Need ifg.py file
import numpy as np
import pandas as pd

def standardize_smiles(smiles):
    """Yields SMILES in Canonical form.
       smiles: SMILES values
    """
    if type(smiles) == list or type(smiles) == pd.core.series.Series or type(smiles) == np.ndarray:
        return [Chem.MolToSmiles(Chem.MolFromSmiles(smi)) if type(smi) != float else '' for smi in smiles]
        # return ''
    elif type(smiles) == str:
        return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))

def check_similarity(ref_smiles, smiles):
    mol = Chem.MolFromSmiles(smiles)
    mol_fps = AllChem.GetMorganFingerprintAsBitVect(mol, 2)
    similarity = [DataStructs.FingerprintSimilarity(mol_fps, ref) for ref in ref_fps]
    max_sim = max(similarity)
    # max_sim = 1.0
    ind = similarity.index(max_sim)
    return max_sim, ind

## keeping the original code here for records
# def check_carbonate(mol):
#     fgs = identify_functional_groups(mol)
#     for i in range(len(fgs)):
#         if fgs[i].atoms == 'O=C(O)O':
#             return True
#     return False

# def check_fluorosul(mol):
#     fgs = identify_functional_groups(mol)
#     for i in range(len(fgs)):
#         if fgs[i].atoms == 'O=S(=O)F':
#             return True
#     return False

# def calc_frac_classes(df):
#     """Returns a dictionary of classes and their fractions.
#     Note: Returns mutually exclusive population and not actual population"""
#     classes = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
#     classes_ie = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}

#     for i, row in df.iterrows():
#         if type(row['smiles']) == float:
#             continue
#         mol = Chem.MolFromSmiles(row['smiles'])
#         frag_ester = Fragments.fr_ester(mol)
#         frag_sulfone = Fragments.fr_sulfone(mol)
#         frag_ether = Fragments.fr_ether(mol)
#         frag_nitrile = Fragments.fr_nitrile(mol)
#         num_aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
#         if frag_ester >= 1:
#             classes['Esters'].append(row['smiles'])
#             classes_ie['Esters'].append(row['Eox'])
#         elif frag_sulfone >= 1:
#             classes['Sulfone'].append(row['smiles'])
#             classes_ie['Sulfone'].append(row['Eox'])
#         elif check_carbonate(mol):
#             classes['Carbonate'].append(row['smiles'])
#             classes_ie['Carbonate'].append(row['Eox'])
#         elif frag_ether >= 1:
#             classes['Ether'].append(row['smiles'])
#             classes_ie['Ether'].append(row['Eox'])
#         elif frag_nitrile >= 1:
#             classes['Nitriles'].append(row['smiles'])
#             classes_ie['Nitriles'].append(row['Eox'])
#         elif num_aromatic_rings >= 1:
#             classes['Aromatic'].append(row['smiles'])
#             classes_ie['Aromatic'].append(row['Eox'])
#         else:
#             classes['Others'].append(row['smiles'])
#             classes_ie['Others'].append(row['Eox'])

#     tot_len = sum(len(classes[key]) for key in classes)
#     frac = {key: len(classes[key])/tot_len * 100 for key in classes}
#     return classes, classes_ie, frac

# class fgrp_analyzer_:
#     def __init__(self, mol):
#         self.mol = mol
#         self.fgs = self.identify_functional_groups()

#     def identify_functional_groups(self):
#         return [Chem.MolFromSmarts(fg) for fg in ['O=C(O)O', 'O=S(=O)F']]

#     def check_carbonate(self):
#         for fg in self.fgs:
#             if self.mol.HasSubstructMatch(fg):
#                 return True
#         return False

#     def check_fluorosul(self):
#         for fg in self.fgs:
#             if self.mol.HasSubstructMatch(fg):
#                 return True
#         return False

#     @staticmethod
#     def calc_frac_fgrps_ex(df):
#         """Returns a dictionary of classes and their fractions.
#         Note: Returns mutually exclusive population and not actual population"""
#         classes = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
#         classes_ie = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}

#         for i, row in df.iterrows():
#             if type(row['smiles']) == float:
#                 continue
#             mol = Chem.MolFromSmiles(row['smiles'])
#             frag_ester = Fragments.fr_ester(mol)
#             frag_sulfone = Fragments.fr_sulfone(mol)
#             frag_ether = Fragments.fr_ether(mol)
#             frag_nitrile = Fragments.fr_nitrile(mol)
#             num_aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
#             if frag_ester >= 1:
#                 classes['Esters'].append(row['smiles'])
#                 classes_ie['Esters'].append(row['Eox'])
#             elif frag_sulfone >= 1:
#                 classes['Sulfone'].append(row['smiles'])
#                 classes_ie['Sulfone'].append(row['Eox'])
#             elif self.check_carbonate(mol):
#                 classes['Carbonate'].append(row['smiles'])
#                 classes_ie['Carbonate'].append(row['Eox'])
#             elif frag_ether >= 1:
#                 classes['Ether'].append(row['smiles'])
#                 classes_ie['Ether'].append(row['Eox'])
#             elif frag_nitrile >= 1:
#                 classes['Nitriles'].append(row['smiles'])
#                 classes_ie['Nitriles'].append(row['Eox'])
#             elif num_aromatic_rings >= 1:
#                 classes['Aromatic'].append(row['smiles'])
#                 classes_ie['Aromatic'].append(row['Eox'])
#             else:
#                 classes['Others'].append(row['smiles'])
#                 classes_ie['Others'].append(row['Eox'])

#         tot_len = sum(len(classes[key]) for key in classes)
#         frac = {key: len(classes[key])/tot_len * 100 for key in classes}
#         return classes, classes_ie, frac
    
class fgrp_analyzer:
    def __init__(self, df, smiles_column='smiles', target_column='Eox'):
        self.df = df
        self.smiles_column = smiles_column
        self.target_column = target_column
        self.fgs = self.identify_functional_groups()

    def identify_functional_groups(self):
        return [Chem.MolFromSmiles(fg) for fg in ['C(=O)O', 'S(=O)(=O)F']]

    def check_carbonate(self, mol):
        for fg in self.fgs:
            if mol.HasSubstructMatch(Chem.MolFromSmiles('O=C(O)O')):
                return True
        return False

    def check_fluorosul(self, mol):
        for fg in self.fgs:
            if mol.HasSubstructMatch(Chem.MolFromSmiles('O=S(=O)F')):
                return True
        return False

    def calc_frac_fgrps(self):
        """Returns a DataFrame with classes and their fractions for each row."""
        classes = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
        # classes_ie = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
        frac = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
        # self.df['fgrp_class'] = ['']*len(self.df)
        self.df['fgrp_class'] = 'Others'

        for i, row in self.df.iterrows():
            if type(row[self.smiles_column]) == float:
                for key in classes:
                    classes[key].append('')
                    # classes_ie[key].append('')
                    frac[key].append('')
                continue

            mol = Chem.MolFromSmiles(row[self.smiles_column])
            frag_ester = Fragments.fr_ester(mol)
            frag_sulfone = Fragments.fr_sulfone(mol)
            frag_ether = Fragments.fr_ether(mol)
            frag_nitrile = Fragments.fr_nitrile(mol)
            num_aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)

            if frag_ester >= 1:
                classes['Esters'].append(row[self.smiles_column])
            if frag_sulfone >= 1:
                classes['Sulfone'].append(row[self.smiles_column])
            if self.check_carbonate(mol):
                classes['Carbonate'].append(row[self.smiles_column])
            if frag_ether >= 1 and not self.check_carbonate(mol) and frag_ester == 0:
                classes['Ether'].append(row[self.smiles_column])
            if frag_nitrile >= 1:
                classes['Nitriles'].append(row[self.smiles_column])
            if num_aromatic_rings >= 1:
                classes['Aromatic'].append(row[self.smiles_column])
            elif num_aromatic_rings == 0 and frag_ester == 0 and frag_sulfone == 0 and frag_ether == 0 and frag_nitrile == 0 and not self.check_carbonate(mol):
                classes['Others'].append(row[self.smiles_column])

        tot_len = sum(len(classes[key]) for key in classes)
        for key in frac:
            frac[key].append(len(classes[key])/tot_len * 100)

        for k, v in classes.items():
            self.df.loc[self.df[self.smiles_column].isin(v), 'fgrp_class'] = k

        # return classes, classes_ie, frac
        return self.df, frac
    
#     def calc_frac_fgrps_ex(df):
#         """Returns a dictionary of classes and their fractions.
#         Note: Returns mutually exclusive population and not actual population"""
#         classes = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}
#         classes_ie = {'Carbonate':[], 'Sulfone':[], 'Ether':[], "Esters":[], "Nitriles":[], "Aromatic":[], "Others":[]}

#         for i, row in df.iterrows():
#             if type(row['smiles']) == float:
#                 continue
#             mol = Chem.MolFromSmiles(row['smiles'])
#             frag_ester = Fragments.fr_ester(mol)
#             frag_sulfone = Fragments.fr_sulfone(mol)
#             frag_ether = Fragments.fr_ether(mol)
#             frag_nitrile = Fragments.fr_nitrile(mol)
#             num_aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
#             if frag_ester >= 1:
#                 classes['Esters'].append(row['smiles'])
#                 classes_ie['Esters'].append(row['Eox'])
#             elif frag_sulfone >= 1:
#                 classes['Sulfone'].append(row['smiles'])
#                 classes_ie['Sulfone'].append(row['Eox'])
#             elif self.check_carbonate(mol):
#                 classes['Carbonate'].append(row['smiles'])
#                 classes_ie['Carbonate'].append(row['Eox'])
#             elif frag_ether >= 1:
#                 classes['Ether'].append(row['smiles'])
#                 classes_ie['Ether'].append(row['Eox'])
#             elif frag_nitrile >= 1:
#                 classes['Nitriles'].append(row['smiles'])
#                 classes_ie['Nitriles'].append(row['Eox'])
#             elif num_aromatic_rings >= 1:
#                 classes['Aromatic'].append(row['smiles'])
#                 classes_ie['Aromatic'].append(row['Eox'])
#             else:
#                 classes['Others'].append(row['smiles'])
#                 classes_ie['Others'].append(row['Eox'])

#         tot_len = sum(len(classes[key]) for key in classes)
#         frac = {key: len(classes[key])/tot_len * 100 for key in classes}
#         return classes, classes_ie, frac