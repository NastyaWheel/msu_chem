---
name: drug_likeness
description: Evaluate Lipinski rule-of-five violations.
---
1. Validate SMILES. Stop if invalid.
2. Calculate molecular weight, LogP, HBD and HBA using tools.
3. Count violations: weight > 500, LogP > 5, HBD > 5, HBA > 10.
4. Report requested values. No more than one violation is acceptable under this heuristic.
5. This is not proof of safety, efficacy or bioavailability.
