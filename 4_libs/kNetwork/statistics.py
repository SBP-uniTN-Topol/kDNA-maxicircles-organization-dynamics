import numpy as np
from sklearn import linear_model

def autocorrelation(x):
    """
    Calculates the autocorrelation of a given array.

    Parameters:
    x (ndarray): The input array.

    Returns:
    ndarray: The autocorrelation array.

    """
    corr = np.zeros_like(x)
    m = x.mean()
    corr[0] = x.var()
    for tau in range(1, x.shape[0]):
        corr[tau] = ((x[tau:] - m) * (x[:-tau] - m)).mean()

    return corr / corr[0]



def linear_fit(x_train, y_train, verbose=True):
    model = linear_model.LinearRegression()
    model.fit(x_train.reshape(-1, 1), y_train)
    m_fit = model.coef_[0]
    q_fit = model.intercept_

    if verbose:
        print(f"fit: y = {m_fit:.3f}x{q_fit:+.3f}")

    return m_fit, q_fit



def compute_equilibration_time(t, y):
    """
        Function yet to be implemented. The output is a dummy equal to 5% the total length of the simulation for now.
            t_eq = t[y.shape[0]//20]

        Parameters:
            t (ndarray): The time array.
            y (ndarray): The observable array.

        Returns:
            int: The equilibration time index.
            float: The equilibration time.
    """
    # Assume that after half of the simulation the system is equilibrated
    half_length = y.shape[0]//2 
    m, s = y[half_length:].mean(), y[half_length:].std()


    # Compute the time index where 5% is out of the 2 standard deviations from the mean
    mask = (m-2*s < y) & (y < m+2*s)
    cs = np.cumsum(mask) / np.sum(mask)
    teq_idx = (np.abs(cs - 0.05)).argmin()

    return teq_idx, t[teq_idx], m, s