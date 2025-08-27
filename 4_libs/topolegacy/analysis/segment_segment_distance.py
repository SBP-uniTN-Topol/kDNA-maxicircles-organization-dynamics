import numpy as np

def minimal_point_segment_distance(P, s, e):
    """
    Compute the closest point on a segment to a given point and the distance between them.

    Parameters:
        P (np.ndarray): A 3D point as a NumPy array.
        s (np.ndarray): Start point of the segment.
        e (np.ndarray): End point of the segment.

    Returns:
        tuple:
            - Q (np.ndarray): Closest point on the segment to P.
            - distance (float): Euclidean distance between P and Q.

    Notes:
        If the segment is degenerate (i.e., s == e), returns s as the closest point.

    Formulas come from the minimum of
    $D(\alpha) = ||P - (s + \alpha(e - s))||^2$
    where \alpha is a parameter that varies along the segment.
    """
    v = e - s
    nv = np.dot(v, v)
    if nv == 0:
        # Segment is degenerate, return starting point
        return s, np.linalg.norm(P - s)

    alpha = np.dot(P - s, v) / nv
    alpha = np.clip(alpha, 0, 1)  # Clamp alpha to the segment bounds

    # if closest point is the start of the segment alpha = 0
    # if closest point is the end of the segment alpha = 1
    # else just calculate the point on the segment
    Q = s + alpha * v
    return Q, np.linalg.norm(P - Q)




def minimal_segment_segment_distance(s1, e1, s2, e2, return_alpha_beta=False):
    """
    Compute the closest points between two finite segments and the distance between them.

    Parameters:
        s1, e1 (np.ndarray): Start and end points of the first segment.
        s2, e2 (np.ndarray): Start and end points of the second segment.

    Returns:
        tuple:
            - p (np.ndarray): Closest point on the first segment.
            - q (np.ndarray): Closest point on the second segment.
            - distance (float): Euclidean distance between p and q.

    Notes:
        Handles degenerate segments (points), clamping to segment bounds when needed.
        Falls back to brute-force comparisons when both projections lie outside segment ranges.

    Formulas come from the minimum of
    $D(\alpha, \beta) = ||(\vec{s}_2 + \alpha(\vec{e}_2-\vec{s}_2)) - (\vec{s}_1 + \beta(\vec{e}_1-\vec{s}_1))||^2$
    where \alpha and \beta are parameters that vary along the segments. It was
    also set $\vec{r} = \vec{s}_2 - \vec{s}_1$.
    """
    v1 = e1 - s1
    v2 = e2 - s2
    nv1 = np.dot(v1, v1)
    nv2 = np.dot(v2, v2)

    if nv1 == 0 and nv2 == 0:
        # Both segments are points
        return s1, s2, np.linalg.norm(s1 - s2)
    elif nv1 == 0:
        # First segment is a point
        q, d = minimal_point_segment_distance(s1, s2, e2)
        return s1, q, d
    elif nv2 == 0:
        p, d = minimal_point_segment_distance(s2, s1, e1)
        return p, s2, d

    # Compute the projections of the points onto the segments
    r = s2 - s1
    dot_v12 = np.dot(v1, v2)
    dot_v1r = np.dot(v1, r)
    dot_v2r = np.dot(v2, r)

    # Math trial 1
    beta = ( dot_v2r + dot_v1r * dot_v12/nv1 ) * nv1 / (dot_v12**2 - nv1*nv2)
    alpha = beta*dot_v12/nv1 + dot_v1r/nv1

    # Math trial 2
    alpha2 = ( dot_v2r*dot_v12 - dot_v1r*nv2) / ( dot_v12**2 - nv1*nv2 )
    beta2  = ( -1* dot_v1r + alpha2 * nv1 ) / dot_v12

    #print(f"alpha={alpha}, beta={beta}")
    #print(f"alpha2={alpha2}, beta2={beta2}")
    alpha = alpha2
    beta = beta2


    # Clamp alpha and beta to the segment bounds
    alpha_inbound = 0 < alpha < 1
    beta_inbound  = 0 < beta  < 1
    #print(f"alpha={alpha}, beta={beta}, alpha_inbound={alpha_inbound}, beta_inbound={beta_inbound}")

    if alpha_inbound and beta_inbound:
        # Both projections are within the segments
        p = s1 + alpha * v1
        q = s2 + beta * v2
        distance = np.linalg.norm(p - q)
        #print(f"Both projections are within the segments: alpha={alpha}, beta={beta}, distance={distance}, p={p}, q={q}")
        if np.dot(p-q, v1) > 0.00000001:
            print(f"Warning: p and q are not orthogonal, check the math! alpha={alpha}, beta={beta}, {np.dot(p-q, v1)}, {np.dot(p-q, v2)}")
    elif alpha_inbound:
        beta = np.clip(beta, 0, 1)
        q = s2 + beta * v2
        p, distance = minimal_point_segment_distance(q, s1, e1)
        #print(f"First projection is within the segment: alpha={alpha}, beta={beta}, distance={distance}, p={p}, q={q}")
    elif beta_inbound:
        alpha = np.clip(alpha, 0, 1)
        p = s1 + alpha * v1
        q, distance = minimal_point_segment_distance(p, s2, e2)
        #print(f"Second projection is within the segment: alpha={alpha}, beta={beta}, distance={distance}, p={p}, q={q}")
    else:
        # Both projections are outside the segments, use brute-force comparison
        # between the endpoints of the segments
        candidates = [
            (s1, s2), (s1, e2), (e1, s2), (e1, e2)
        ]
        distances = [np.linalg.norm(p - q) for p, q in candidates]
        min_index = np.argmin(distances)
        p, q = candidates[min_index]
        distance = distances[min_index]
        #print(f"Both projections are outside the segments, using brute-force: "
        #      f"distance={distance}, p={p}, q={q}")
    
    #print(f"Final value of alpha={alpha},  beta= {beta}")
    #print(f"Final result: p={p}, q={q}, distance={distance}")
    #print(f"Types: p={p.dtype}, q={q.dtype}, distance={type(distance)}, alpha={type(alpha)}, beta={type(beta)}")

    if return_alpha_beta:
        return p, q, distance, alpha, beta
    else:
        return p, q, distance
    







# minimal_segment_segment_distance test
#from plotly import graph_objects as go

## Test 1
#s1 = np.array([-241.6493, -103.3449, 39.12607]) + 10
#e1 = np.array([-239.3429, -103.3463, 40.00677])
#s2 = np.array([-241.0623, -106.1153, 39.12607])
#e2 = np.array([-241.645,  -100.5796, 37.05265])

## Test 2
#s1 = np.array([0, 0, 0])
#e1 = np.array([1, 1, 0])
#s2 = np.array([1, 0, 0])
#e2 = np.array([0, 1, 0]) + 1

#p, q, d = minimal_segment_segment_distance(s1, e1, s2, e2)
#print(f"Closest points: {p}, {q}, Distance: {d}")


#fig = go.Figure()
#fig.add_trace(go.Scatter3d( x=[s1[0], e1[0]], y=[s1[1], e1[1]], z=[s1[2], e1[2]], mode='lines+markers', line=dict(color='blue', width=5), marker=dict(size=5, color='blue'), name='Segment 1' ))
#fig.add_trace(go.Scatter3d( x=[s2[0], e2[0]], y=[s2[1], e2[1]], z=[s2[2], e2[2]], mode='lines+markers', line=dict(color='red', width=5), marker=dict(size=5, color='red'), name='Segment 2' ))
#fig.add_trace(go.Scatter3d( x=[p[0]], y=[p[1]], z=[p[2]], mode='markers', marker=dict(size=10, color='green'), name='Closest Point on Segment 1' ))
#fig.add_trace(go.Scatter3d( x=[q[0]], y=[q[1]], z=[q[2]], mode='markers', marker=dict(size=10, color='orange'), name='Closest Point on Segment 2'))

#fig.update_layout( title='Closest Points Between Two Segments', scene=dict( xaxis=dict(title='X'), yaxis=dict(title='Y'), zaxis=dict(title='Z') ),
#    width=800, height=800)
#fig.show()