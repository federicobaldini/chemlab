/** Ready-made molecules for the "Examples" menu, grouped. */
export interface Example {
  name: string;
  smiles: string;
}

export const EXAMPLE_GROUPS: { label: string; items: Example[] }[] = [
  {
    label: 'Everyday molecules',
    items: [
      { name: 'Water', smiles: 'O' },
      { name: 'Carbon dioxide', smiles: 'O=C=O' },
      { name: 'Ammonia', smiles: 'N' },
      { name: 'Methane', smiles: 'C' },
      { name: 'Ethanol', smiles: 'CCO' },
      { name: 'Acetic acid', smiles: 'CC(=O)O' },
      { name: 'Benzene', smiles: 'c1ccccc1' },
      { name: 'Cyclohexane', smiles: 'C1CCCCC1' },
      { name: 'Glucose', smiles: 'OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O' },
      { name: 'Vitamin C', smiles: 'OC[C@H](O)[C@H]1OC(=O)C(O)=C1O' },
      { name: 'Capsaicin', smiles: 'COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O' },
    ],
  },
  {
    label: 'Drugs and hormones',
    items: [
      { name: 'Caffeine', smiles: 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' },
      { name: 'Aspirin', smiles: 'CC(=O)Oc1ccccc1C(=O)O' },
      { name: 'Paracetamol', smiles: 'CC(=O)Nc1ccc(O)cc1' },
      { name: 'Ibuprofen', smiles: 'CC(C)Cc1ccc(cc1)C(C)C(=O)O' },
      { name: 'Nicotine', smiles: 'CN1CCC[C@H]1c1cccnc1' },
      { name: 'Penicillin G', smiles: 'CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)Cc1ccccc1)C(=O)O)C' },
      { name: 'Adrenaline', smiles: 'CNC[C@H](O)c1ccc(O)c(O)c1' },
      { name: 'Dopamine', smiles: 'NCCc1ccc(O)c(O)c1' },
      { name: 'Serotonin', smiles: 'NCCc1c[nH]c2ccc(O)cc12' },
      { name: 'Testosterone', smiles: 'C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@@H]2O' },
      { name: 'Cholesterol', smiles: 'C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C' },
    ],
  },
  {
    label: 'Building blocks of life',
    items: [
      { name: 'Glycine', smiles: 'NCC(=O)O' },
      { name: 'Alanine', smiles: 'C[C@@H](C(=O)O)N' },
      { name: 'Adenine', smiles: 'Nc1ncnc2[nH]cnc12' },
      { name: 'Guanine', smiles: 'Nc1nc2[nH]cnc2c(=O)[nH]1' },
      { name: 'Cytosine', smiles: 'Nc1cc[nH]c(=O)n1' },
      { name: 'Thymine', smiles: 'Cc1c[nH]c(=O)[nH]c1=O' },
      { name: 'Uracil', smiles: 'O=c1cc[nH]c(=O)[nH]1' },
    ],
  },
  {
    label: 'Reactive species',
    items: [
      { name: 'Hydrogen atom H·', smiles: '[H]' },
      { name: 'Proton H⁺', smiles: '[H+]' },
      { name: 'Hydroxide OH⁻', smiles: '[OH-]' },
      { name: 'Hydroxyl radical OH·', smiles: '[OH]' },
      { name: 'Methyl radical CH₃·', smiles: '[CH3]' },
      { name: 'Amino radical NH₂·', smiles: '[NH2]' },
      { name: 'Chlorine atom Cl·', smiles: '[Cl]' },
    ],
  },
  {
    label: 'Inorganic',
    items: [
      { name: 'Sulfur hexafluoride', smiles: 'FS(F)(F)(F)(F)F' },
      { name: 'Xenon tetrafluoride', smiles: 'F[Xe](F)(F)F' },
      { name: 'Tetrachloroplatinate', smiles: 'Cl[Pt-2](Cl)(Cl)Cl' },
      { name: 'Phosphoric acid', smiles: 'OP(O)(O)=O' },
    ],
  },
];
