
import networkx as nx
import numpy as np

from scipy.spatial.distance import cdist
####################
# Sub parsers
####################
def parse_masses(f):
    """
    Parse a line from a LAMMPS data file.
    """
    f.readline() # This should be an empty line

    masses = {}
    while( (line := f.readline()) != "\n"):
        line = line.split("#")[0].strip() # Remove any comment
        id, mass = line.split()
        masses[int(id)] = float(mass)
    return masses    

def parse_atoms(f, box):
    f.readline() # This should be an empty line

    atoms = {}
    while( (line := f.readline()) != "\n"):
        line = line.split("#")[0].strip() # Remove any comment
        line = line.split()
        if len(line) == 6:
            at_id, mol_id, type, x, y, z = line
            nx = ny = nz = 0
        else:
            at_id, mol_id, type, x, y, z, nx, ny, nz = line
        atoms[int(at_id)] = {
            "at_id": int(at_id),
            "type": int(type),
            "mol_id": int(mol_id),
            "x": float(x) + float(nx)*(box["xhi"] - box["xlo"]),
            "y": float(y) + float(ny)*(box["yhi"] - box["ylo"]),
            "z": float(z) + float(nz)*(box["zhi"] - box["zlo"]),
        }
    return atoms 

def parse_bonds(f):
    f.readline() # This should be an empty line
    bonds = {}
    while( len(line := f.readline()) > 3):
        line = line.split("#")[0].strip() # Remove any comment
        bond_id, type, at1, at2 = line.split()
        bonds[int(bond_id)] = {
            "bond_id": int(bond_id),
            "type": int(type),
            "at1": int(at1),
            "at2": int(at2),
        }
    return bonds


def topology_network_from(dat_file):
    box = {}
    # Parse file
    with open(dat_file, "r") as f:
        while(line := f.readline()):
            line = line.split("#")[0].strip() # Remove any comment
            if "Masses" in line:
                masses = parse_masses(f)
            elif "Atoms" in line:
                atoms = parse_atoms(f, box)
            elif "Bonds" in line:
                bonds = parse_bonds(f)
            elif "xlo" in line:
                box["xlo"], box["xhi"] = map(float, line.split()[:2])
            elif "ylo" in line:
                box["ylo"], box["yhi"] = map(float, line.split()[:2])
            elif "zlo" in line:
                box["zlo"], box["zhi"] = map(float, line.split()[:2])
                
    nx_topology = nx.empty_graph()
    for atom in atoms.values():
        x = atom["x"]
        y = atom["y"]
        z = atom["z"]

        nx_topology.add_node(atom["at_id"], **{
            "at_id": atom["at_id"],
            "type": atom["type"],
            "mol_id": atom["mol_id"],
            "pos": np.array([x, y]), # It would be cool to use PCA here
            "pos3D": np.array([x, y, z]),
            "mass": masses[atom["type"]],
            "color": "blue" if atom["type"] == 1 else "red"
        })

    for bond in bonds.values():
        nx_topology.add_edge(bond["at1"], bond["at2"], **{
            "bond_id": bond["bond_id"],
            "type": bond["type"],
            "color": "blue" if bond["type"] == 1 else "red",
        })

    return nx_topology



def ring_topology(nx_topology, compute_linking=False):
    ring_network = nx.empty_graph()

    for bead in nx_topology.nodes():
        at_id = nx_topology.nodes[bead]["at_id"]
        mol_id = nx_topology.nodes[bead]["mol_id"]
        x, y, z = nx_topology.nodes[bead]["pos3D"]

        if mol_id in ring_network.nodes:
            ring_network.add_node(mol_id, **{
                "mol_id": mol_id,
                "at_counter": 1+ring_network.nodes[mol_id]["at_counter"],
                "beads": ring_network.nodes[mol_id]["beads"] + [ at_id ],
                "pos3D": np.array([x, y, z]) + ring_network.nodes[mol_id]["pos3D"],
            })
        else:
            ring_network.add_node(mol_id, **{
                "mol_id": mol_id,
                "at_counter": 1,
                "beads": [ at_id ],
                "pos3D": np.array([x, y, z]),
            })
    else:
        for ring in ring_network.nodes():
            ring_network.add_node(ring_network.nodes[ring]["mol_id"], **{
                    "mol_id":       ring_network.nodes[ring]["mol_id"],
                    "at_counter":   ring_network.nodes[ring]["at_counter"],
                    "pos":          ring_network.nodes[ring]["pos3D"][:2] / ring_network.nodes[ring]["at_counter"],
                    "pos3D":        ring_network.nodes[ring]["pos3D"]     / ring_network.nodes[ring]["at_counter"],
                    "color":        "red" if ring_network.nodes[ring]["mol_id"] > 604 else "blue",         
                })
            
    
    all_rings = list(ring_network.nodes())
    all_rings.sort()

    for ring1 in all_rings:
        ring1_beads = ring_network.nodes[ring1]["beads"]; ring1_beads.sort()
        pos1 = np.empty((ring_network.nodes[ring1]["at_counter"], 3))
        for i, bead in enumerate(ring_network.nodes[ring1]["beads"]):
            pos1[i] = nx_topology.nodes[bead]["pos3D"]
        inter_distance1 = cdist(pos1, pos1, metric='euclidean')

        for ring2 in all_rings:
            if ring2 <= ring1:
                continue
            print(f"Checking rings {ring1} and {ring2} out of {len(ring_network.nodes())}\r", end="")
            
            pos2 = np.empty((ring_network.nodes[ring2]["at_counter"], 3))
            for i, bead in enumerate(ring_network.nodes[ring2]["beads"]):
                pos2[i] = nx_topology.nodes[bead]["pos3D"]
            inter_distance2 = cdist(pos2, pos2, metric='euclidean')

            intra_distance = cdist(pos1, pos2, metric='euclidean')
            if intra_distance.min() > max( inter_distance1.max(), inter_distance2.max() ):
                # If the two rings are too far apart they can't be linked
                continue

            # Let's compute the linking number between the two rings
            # We will use the Gauss linking number        
            ring2_beads = ring_network.nodes[ring2]["beads"]; ring2_beads.sort()

            linking_number = 0
            previous_bead1 = ring1_beads[0]
            for bead1 in ring1_beads[1:] + [ring1_beads[0]]:
                p2 = nx_topology.nodes[bead1]["pos3D"]
                p1 = nx_topology.nodes[previous_bead1]["pos3D"]

                previous_bead2 = ring2_beads[0]
                for bead2 in ring2_beads[1:] + [ring2_beads[0]]:
                    p4 = nx_topology.nodes[bead2]["pos3D"]
                    p3 = nx_topology.nodes[previous_bead2]["pos3D"]
                    linking_number += intersect(p1, p2, p3, p4)

                    previous_bead2 = bead2
                previous_bead1 = bead1


            linking_number //= 2
            if linking_number != 0:
                ring_network.add_edge(ring1, ring2, **{
                    "linking_number": linking_number,
                    "color": "blue" if (nx_topology.nodes[bead1]["type"]==2 or nx_topology.nodes[bead2]["type"]==2) else "red",
                }) 
    return ring_network







#######################################################
# Linking utilities adapted from Davide Breoni's code #
#######################################################
def line(A, B):
    a = B[1] - A[1]
    b = A[0] - B[0]
    c = a * A[0] + b * A[1]
    return a, b, c

def find_intersect_point(A, B, C, D):
    L1 = line(A, B)
    L2 = line(C, D)
    Det = L1[0] * L2[1] - L1[1] * L2[0]
    if Det != 0:
        Detx = L1[2] * L2[1] - L1[1] * L2[2]
        Dety = L1[0] * L2[2] - L1[2] * L2[0]
        x = Detx / Det
        y = Dety / Det
        return x, y
    else:
        print("Intersection is at vertex!")
        return (None)


def ABaboveCDatIntersection(A, B, C, D):
    # Checks if the segment AB is above CD at the intersection point
    x, y = find_intersect_point(A, B, C, D)
    m1 = (x - A[0]) / (B[0] - A[0])
    m2 = (x - C[0]) / (D[0] - C[0])
    z1 = A[2] + (B[2] - A[2]) * m1
    z2 = C[2] + (D[2] - C[2]) * m2
    return z1 > z2


def ccw(A, B, C):  #checks if three points are countercklockwise
    return (C[1] - A[1]) * (B[0] - A[0]) > (B[1] - A[1]) * (C[0] - A[0])


# Return true if line segments AB and CD intersect
def intersect(A, B, C, D):
    crossing = (ccw(A, C, D) != ccw(B, C, D)) & (ccw(A, B, C) != ccw(A, B, D))  #checks if two segments intersect
    if not crossing:
        total_sign = 0
    else:
        seg_top = ABaboveCDatIntersection(A, B, C, D)   # z_of_line(A, B) > z_of_line(C, D) @ intersection
        total_sign = ((ccw(A, B, D) == seg_top) * 2 - 1).sum()  #if "AB is above CD" and "ABD are countercklockwise" are the same, Lk=+1, otherwise Lk=-1
    return total_sign