import numpy as np


def compute_gyration_tensor_diagonal(time, coordinates):
    """
    Computes the diagonal elements of the gyration tensor for a given set of coordinates.
    Parameters:
        coordinates (pandas.DataFrame): A DataFrame containing the coordinates of the particles.
    Returns:
        np.array: The three diagonal elements of the gyration tensor sorted from largest to smallest.
    """
    xyz = ["x", "y", "z"]
    gyration_tensor = coordinates.groupby("frame")[xyz].cov()
    A = gyration_tensor.to_numpy().reshape((time.shape[0], 3, 3))
    lambda2 = np.zeros( (A.shape[0], 3) )

    # Diagonalize the gyration tensor
    for i in range(A.shape[0]):
        eigvals_rw, eigvecs_rw = np.linalg.eig(A[i])
        l2 = list(eigvals_rw)
        l2.sort(reverse=True)
        lambda2[i, 0] = l2[0] # Largest eigenvalue
        lambda2[i, 1] = l2[1] # Middle eigenvalue 
        lambda2[i, 2] = l2[2] # Smallest eigenvalue

    return lambda2