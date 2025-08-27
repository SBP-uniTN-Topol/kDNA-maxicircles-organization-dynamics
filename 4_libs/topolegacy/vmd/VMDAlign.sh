#!/usr/bin/env bash
set -e
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 TOPOLOGY_FILE TRAJECTORY_FILE OUTPUT_FILE" >&2
    exit 1
fi

# This script aligns a LAMMPS trajectory to the first frame using VMD.
printf "Aligning trajectory to the first frame.\n"
printf "Working directory: $PWD\n"
printf "Number of arguments: $#\n"


# Input arguments
TOPO=$1
TRAJ=$2
OUTPUT_FILE=$3

# Temporary files
TMP_ALIGNED=$(mktemp TMP_ALIGNED.XXXXXX.lammpstrj)
TMP_TIMESTEPS=$(mktemp TMP_TIMESTEPS.XXXXXX.dat)
trap 'rm -f "$TMP_TIMESTEPS" "$TMP_ALIGNED"' EXIT


printf "Topology file: $TOPO\n"
printf "Trajectory file: $TRAJ\n"
printf "Output file: $OUTPUT_FILE\n"
printf "VMD path: $(which vmd)\n"
printf "Temporary files: $TMP_ALIGNED, $TMP_TIMESTEPS\n"


printf "Aligning trajectory to the last frame.\n\n\n"
vmd -dispdev text -eofexit -args "$TOPO" "$TRAJ" "$TMP_ALIGNED" < "$(dirname $0)/VMDAlign.tcl"

if [[ ! -s "$TMP_ALIGNED" ]]; then
    echo "ERROR: VMD failed to produce a valid aligned trajectory." >&2
    exit 1
fi
printf "\n\n\nTrajectory aligned.\n"



printf "Extracting TIMESTEPS from $TRAJ.\n"
awk '
/ITEM: TIMESTEP/ {
    getline;
    print
    }
' "$TRAJ" > "$TMP_TIMESTEPS"



printf "Converting Aligned trajectory to molecular format with correct timesteps.\n"
LC_NUMERIC=C awk '
BEGIN {
    ts_idx=0
    TIMESTEP=0
    readtimestep=0
    readnatoms=0
    readbox=0
    step=0
}

###############################
# LOGIC FOR THE TOPOLOGY FILE #
###############################
# Read molId and type from topology file (first argument)
FILENAME == ARGV[1] && $0 !~ /[a-df-zA-DF-Z]/ && (NF==6 ||NF == 9) {
    mol[$1] = $2
    type[$1] = $3
    next
}

###############################
# LOGIC FOR THE TIMESTEP FILE #
###############################
# Read timesteps from the trajectory file (second argument)
FILENAME == ARGV[2] {
    ts[++ts_idx] = $1
    next
}

################################
# LOGIC FOR THE LAMMPSTRJ FILE #
################################
# Restore the correct format and timesteps in the output file
### READ HEADER FOR TIMESTEPS ###
FILENAME == ARGV[3] && $0~/ITEM: TIMESTEP/ {
    readtimestep=1
    next
}

### READ NUMBER OF ATOMS ###
FILENAME == ARGV[3] && $0~/ITEM: NUMBER OF ATOMS/ {
    readnatoms=1
    next
}

### READ BOX BOUNDS ###
FILENAME == ARGV[3] && $0~/ITEM: BOX BOUNDS/ {
    readbox=3
    next
}


# ChatGPT says: If you are paranoid about file corruption or broken VMD output, you could catch anything unexpected:
# And, hell, I am paranoid about file corruption or broken VMD output.
FILENAME == ARGV[3] && $0 ~ /^ITEM:/ && $0 !~ /^(ITEM: (TIMESTEP|NUMBER OF ATOMS|BOX BOUNDS|ATOMS))/ {
    print "Warning: unknown ITEM line: " $0 > "/dev/stderr"
}
### END ###



##############################
# LOGIC FOR THE OUTPUT FILE #
##############################
readtimestep==1 {
    readtimestep=0
    TIMESTEP = ts[++step]  # fetch the correct timestep
    printf("ITEM: TIMESTEP\n")
    printf("%d\n", TIMESTEP)
    next
}

readnatoms==1 {
    readnatoms=0
    NATOMS=$0
    printf("ITEM: NUMBER OF ATOMS\n")
    printf("%d\n", NATOMS)
    next
}

readbox>0 {
    if(readbox==3) {
        printf("ITEM: BOX BOUNDS pp pp pp\n")
    }
    readbox--
    printf("%+18.16e %+18.16e\n", $1, $2)
    next
}

FILENAME == ARGV[3] && $0~/ITEM: ATOMS/ {
    printf("ITEM: ATOMS id mol type xu yu zu\n")
}

FILENAME == ARGV[3] && $0!~/[a-df-zA-DF-Z]/ && NF==5 {
    printf("%5d %3d %1d %+3.3f %+3.3f %+3.3f\n", $1, mol[$1], type[$1], $3, $4, $5)
}
' "$TOPO" "$TMP_TIMESTEPS" "$TMP_ALIGNED" > "$OUTPUT_FILE"

printf "Trajectory converted to molecular format.\n"