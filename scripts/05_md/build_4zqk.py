#!/usr/bin/env python
"""Build the complete 4ZQK complex with MODELLER 10.8:
  - all 26 incomplete side chains (13 in PD-L1 chain A = 47 atoms,
    13 in PD-1 chain B = 54 atoms)
  - the 8-residue unmodelled internal loop of PD-1, auth 85-92
Disulfides CYS40-CYS114 (A) and CYS54-CYS123 (B) are patched explicitly rather than
left to a distance guess.  5 models are built and the best DOPE score is kept.
TOOL: MODELLER 10.8 (Sali & Blundell 1993, JMB 234:779-815; Webb & Sali 2016,
Methods Mol Biol 1137:1-15), licensed install in a local conda env.
"""
from modeller import *
from modeller.automodel import *

log.verbose()
env = Environ()
env.io.atom_files_directory = ['.']
env.io.hetatm = False
env.io.water = False

class MyModel(AutoModel):
    def special_patches(self, aln):
        # MODELLER numbers the target CONTINUOUSLY 1-229 across chains, so chain B's
        # CYS54/CYS123 are residues 137/206, not 22/91.  Verified by generate_topology.
        self.patch(residue_type='DISU', residues=(self.residues['23:A'], self.residues['97:A']))
        self.patch(residue_type='DISU', residues=(self.residues['137:B'], self.residues['206:B']))

a = MyModel(env, alnfile='4zqk.ali', knowns='4zqk_tpl', sequence='4zqk_full',
            assess_methods=(assess.DOPE, assess.GA341))
a.starting_model = 1
a.ending_model = 5
a.md_level = refine.slow          # the loop is 8 residues; slow MD refinement on it
a.make()

ok = [x for x in a.outputs if x['failure'] is None]
ok.sort(key=lambda x: x['DOPE score'])
print("\n=== models by DOPE (lower is better) ===")
for x in ok:
    print(f"   {x['name']}  DOPE {x['DOPE score']:.2f}  GA341 {x['GA341 score'][0]:.4f}")
print("BEST:", ok[0]['name'])
open('best_model.txt', 'w').write(ok[0]['name'] + "\n")
