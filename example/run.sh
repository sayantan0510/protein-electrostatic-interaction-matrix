#!/bin/bash
python ../script/protein_electrostatic_interaction_matrix.py --traj system.xtc --top system.tpr --itp-dir ITP_directory/ --mode sc-sc --cutoff 1.2 --electrostatics ewald --outdir results/ --verbose
python ../script/protein_electrostatic_interaction_matrix.py --traj system.xtc --top system.tpr --itp-dir ITP_directory/ --mode bb-bb --cutoff 1.2 --electrostatics ewald --outdir results/ --verbose
python ../script/protein_electrostatic_interaction_matrix.py --traj system.xtc --top system.tpr --itp-dir ITP_directory/ --mode all-all --cutoff 1.2 --electrostatics ewald --outdir results/ --verbose
