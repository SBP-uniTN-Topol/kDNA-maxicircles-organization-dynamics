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

