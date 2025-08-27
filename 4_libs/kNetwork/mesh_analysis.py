import numpy as np
import pandas as pd
from copy import deepcopy
import igl
import scipy as sp

from kNetwork.RingNetworks import RingType, RingLocation


def get_vertices_facets(mesh):
    vertices=[]
    table={}
    facets=[]
    cnt=0
    nodes = mesh.nodes
    for n in nodes:
        if nodes[n]['build_type'] == RingType.MINIRING_DISTORTED:
            mId = nodes[n]['mId']
            vertices.append(nodes[n]['center'])
            table[mId]=cnt
            cnt+=1
    
    # This two loops need to be separated as the first one builds the table and the
    # second one accesses multiple keys at once
    for n in nodes:
        if nodes[n]['build_type'] == RingType.MINIRING_DISTORTED:
            mId = nodes[n]['mId']
            c = n[0]
            r = n[1]
            triangles = [[(c,r),(c+1,r-1),(c+1,r+1)],
                        [(c,r),(c+1,r+1),(c,r+2)]]
        
            for t in triangles:
                if t[1] in nodes and t[2] in nodes:
                    mId1 = nodes[t[1]]['mId']
                    mId2 = nodes[t[2]]['mId']
                    facets.append([table[mId],table[mId1],table[mId2]])


    vertices = np.asarray(vertices)
    facets = np.asarray(facets)
    return vertices, facets




def get_mean_curvature(vertices,facets):
    _, _, k1, k2 = igl.principal_curvature(vertices, facets)
    mean_curv = 0.5 * (k1 + k2)

    m = igl.massmatrix(vertices, facets, igl.MASSMATRIX_TYPE_VORONOI)
    mean_curv = m @ mean_curv

    return mean_curv


def build_mesh(network, rings_com_s):
    mesh = deepcopy(network)
    nodes = mesh.nodes

    for n in nodes:
        if nodes[n]['build_type'] == RingType.MINIRING_DISTORTED:
            idx = nodes[n]['mId']
            nodes[n]['center'] = rings_com_s[idx]
            col = n[0]
            row = n[1]
            mesh_neighs = [ (col+1, row-1), (col+1, row), (col+1, row+1), (col,row+2)]
            for m in mesh_neighs:
                if m in nodes:
                    mesh.add_edge(n,m)
    return mesh


def aggregate(procdata, R, rgs):
    aggdata={'rg':[],'n':[],'border_rg':[],'std_border_rg':[],'mean_curv_sum':[],'std_mean_curv_sum':[],'mean_curv':[],'std_mean_curv':[],'gaussian_curv':[],'std_gaussian_curv':[],'area':[],'std_area':[]}
    for r in rgs:
        df=procdata[f'rg{r:4.2f}_r{R:d}']['data']
        df1=df[df.frame>0]
        aggdata['mean_curv_sum'].append(df1.groupby('frame')['mean_curv'].sum().mean())
        aggdata['std_mean_curv_sum'].append(df1.groupby('frame')['mean_curv'].sum().std())
        aggdata['mean_curv'].append(df1['mean_curv'].mean())
        aggdata['std_mean_curv'].append(df1['mean_curv'].std())
        aggdata['gaussian_curv'].append(df1['gaussian_curv'].mean())
        aggdata['std_gaussian_curv'].append(df1['gaussian_curv'].std())
        aggdata['area'].append(df1['area'].mean())
        aggdata['std_area'].append(df1['area'].std())  
        aggdata['rg'].append(r)
        aggdata['border_rg'].append(df1['border_rg'].mean())
        aggdata['std_border_rg'].append(df1['border_rg'].std())
        aggdata['n'].append(df1.frame.max())
    return aggdata

def get_mesh_props(network, rings_com_s, compute_rg2=True):
    """
    Calculate various properties of a mesh.
    Parameters:
    - network (NetworkX graph): The input network graph.
    - rings_com_s (float): The positions of the CoM of each ring.

    Returns:
    - V (numpy array): The vertices of the mesh.
    - F (numpy array): The facets of the mesh.
    - props_df (pandas DataFrame): DataFrame containing the calculated properties of the mesh.
    - rg2 (float): The squared radius of gyration.
    """
    mesh = build_mesh(network, rings_com_s)
    V, F = get_vertices_facets(mesh)

    # https://libigl.github.io/libigl-python-bindings/tut-chapter1/#curvature-directions
    _, _, k1, k2 = igl.principal_curvature(V, F)


    # https://libigl.github.io/libigl-python-bindings/tut-chapter1/#gaussian-curvature
    mean_curv = 0.5 * (k1 + k2)
    m = igl.massmatrix(V, F, igl.MASSMATRIX_TYPE_VORONOI)
    area = m.diagonal()


    k = igl.gaussian_curvature(V, F)
    #m = igl.massmatrix(V, F, igl.MASSMATRIX_TYPE_VORONOI)
    minv = sp.sparse.diags(1 / m.diagonal())
    kn = minv.dot(k)
    props = {
        'gaussian_curv': k, 
        'mean_curv': mean_curv,
        'area': area,
        'cm_dist': np.linalg.norm(V - V.mean(axis=0),axis=1),
        #'massmatrix': m,
        #'minv': minv,
        'kn': kn
    }




    props_df = pd.DataFrame(data=props)

    border = np.asarray(
        [mesh.nodes[n]['center'] for n in mesh.nodes
          if mesh.nodes[n]['build_type']==RingType.MINIRING_DISTORTED and mesh.nodes[n]['loc']== RingLocation.BORDER]
    ) 
        
    # This is the radius of gyration squared
    rg2 = np.linalg.norm(border - border.mean(), axis=1).var() if compute_rg2 else None

    return V, F, props_df, rg2