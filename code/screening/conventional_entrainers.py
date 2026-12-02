"""The 87 conventional entrainers of the screen, common industrial solvents (name -> SMILES)."""
LIB = {
 # entrainers common in extractive distillation
 "ethylene glycol": "OCCO", "glycerol": "OCC(O)CO", "1,2-propanediol": "CC(O)CO", "diethylene glycol": "OCCOCCO",
 "dimethyl sulfoxide": "CS(C)=O", "sulfolane": "O=S1(=O)CCCC1", "N-methyl-2-pyrrolidone": "CN1CCCC1=O",
 "N,N-dimethylformamide": "CN(C)C=O", "N,N-dimethylacetamide": "CC(=O)N(C)C",
 # alcohols and glycols
 "1-butanol": "CCCCO", "2-butanol": "CCC(C)O", "isobutanol": "CC(C)CO", "1-pentanol": "CCCCCO", "isoamyl alcohol": "CC(C)CCO",
 "1-hexanol": "CCCCCCO", "2-ethylhexanol": "CCCCC(CC)CO", "cyclohexanol": "OC1CCCCC1", "benzyl alcohol": "OCc1ccccc1",
 "furfuryl alcohol": "OCc1ccco1", "1,3-propanediol": "OCCCO", "1,4-butanediol": "OCCCCO", "2,3-butanediol": "CC(O)C(C)O",
 "triethylene glycol": "OCCOCCOCCO", "tetraethylene glycol": "OCCOCCOCCOCCO", "dipropylene glycol": "CC(O)COC(C)CO",
 "hexylene glycol": "CC(O)CC(C)(C)O",
 # glycol ethers
 "2-methoxyethanol": "COCCO", "2-ethoxyethanol": "CCOCCO", "2-butoxyethanol": "CCCCOCCO", "1-methoxy-2-propanol": "COCC(C)O",
 "1-ethoxy-2-propanol": "CCOCC(C)O", "1-butoxy-2-propanol": "CCCCOCC(C)O", "diethylene glycol monomethyl ether": "COCCOCCO",
 "diethylene glycol monoethyl ether": "CCOCCOCCO", "diethylene glycol monobutyl ether": "CCCCOCCOCCO",
 "dipropylene glycol methyl ether": "COCC(C)OCC(C)O", "2-phenoxyethanol": "OCCOc1ccccc1", "1-phenoxy-2-propanol": "CC(O)COc1ccccc1",
 # glymes and ethers
 "diglyme": "COCCOCCOC", "triglyme": "COCCOCCOCCOC", "tetraglyme": "COCCOCCOCCOCCOC", "diethylene glycol diethyl ether": "CCOCCOCCOCC",
 "di-n-butyl ether": "CCCCOCCCC", "anisole": "COc1ccccc1", "diphenyl ether": "c1ccc(Oc2ccccc2)cc1", "1,4-dioxane": "C1COCCO1",
 # ketones
 "methyl isobutyl ketone": "CC(C)CC(C)=O", "cyclohexanone": "O=C1CCCCC1", "cyclopentanone": "O=C1CCCC1", "acetophenone": "CC(=O)c1ccccc1",
 "isophorone": "CC1=CC(=O)CC(C)(C)C1", "diisobutyl ketone": "CC(C)CC(=O)CC(C)C", "2-heptanone": "CCCCCC(C)=O",
 # esters, carbonates, lactones
 "n-butyl acetate": "CCCCOC(C)=O", "isoamyl acetate": "CC(C)CCOC(C)=O", "propylene glycol methyl ether acetate": "COCC(C)OC(C)=O",
 "ethyl lactate": "CCOC(=O)C(C)O", "dimethyl succinate": "COC(=O)CCC(=O)OC", "diethyl phthalate": "CCOC(=O)c1ccccc1C(=O)OCC",
 "dimethyl phthalate": "COC(=O)c1ccccc1C(=O)OC", "diethyl oxalate": "CCOC(=O)C(=O)OCC", "ethylene carbonate": "O=C1OCCO1",
 "propylene carbonate": "CC1COC(=O)O1", "gamma-butyrolactone": "O=C1CCCO1", "triacetin": "CC(=O)OCC(COC(C)=O)OC(C)=O",
 # nitrogen and sulfur
 "N-formylmorpholine": "O=CN1CCOCC1", "N-methylformamide": "CNC=O", "formamide": "NC=O", "benzonitrile": "N#Cc1ccccc1",
 "adiponitrile": "N#CCCCCC#N", "nitrobenzene": "O=[N+]([O-])c1ccccc1",
 # aromatics, halogenated, alkanes
 "toluene": "Cc1ccccc1", "o-xylene": "Cc1ccccc1C", "m-xylene": "Cc1cccc(C)c1", "p-xylene": "Cc1ccc(C)cc1", "ethylbenzene": "CCc1ccccc1",
 "mesitylene": "Cc1cc(C)cc(C)c1", "cumene": "CC(C)c1ccccc1", "chlorobenzene": "Clc1ccccc1", "o-dichlorobenzene": "Clc1ccccc1Cl",
 "tetralin": "c1ccc2c(c1)CCCC2", "n-octane": "CCCCCCCC", "n-decane": "CCCCCCCCCC", "methylcyclohexane": "CC1CCCCC1",
 # phenols and others
 "phenol": "Oc1ccccc1", "m-cresol": "Cc1cccc(O)c1", "furfural": "O=Cc1ccco1",
}
