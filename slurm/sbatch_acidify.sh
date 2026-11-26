#!/bin/bash
# Request three nodes that will not be allocated to others for the duration of the run.
#SBATCH -N1 --exclusive
#SBATCH -t 7-00:0
# Email notifications: configure your own Slurm mail-user setting if needed.
#SBATCH --mail-type=END,FAIL

# Submit from the repository root in the original ProtGPS environment.
python scripts/sequence_preparation/AminoAcidify.py

