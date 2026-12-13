#Code group 8 about Independent Component Analysis for 2 sources 

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar

np.set_printoptions(suppress=True)

n = 6000 # Number of sample
T = 10 # Interval of time : [0..T]
t=np.linspace(0,T,num=n,endpoint=True) #Evenly spaced time point to get sample

def S1(t):
    return np.sin(np.pi*t)

# The first source is a sin wave starts at 0, oscillates between -1 and +1, and completes exactly 5 full cycles over [0, 10]

def S2(t):
    return np.cos(1.7*np.pi*t)

# The second source is a cos wave starts at +1, oscillates between -1 and +1, and ends at -1 at t = 10 (8.5 cycles over [0, 10])

Sample1=S1(t) #Samples of the first source
Sample2=S2(t) #Samples of the second source

S = np.column_stack((Sample1, Sample2)) #Source Matrix

A = np.array([
    [2.0,1.0],
    [3.0,-2.0]
])

#Mixing matrix

X = S @ A.T #Mixed Matrix
X_star = X - np.mean(X, axis=0) #Centering the data
C = 1/n * (X_star.T) @ X_star #Covariance Matrix
Q, D, Q_T = np.linalg.svd(C) #SVD of the Covariance Matrix
D_inv_sqrt = np.diag(1.0/np.sqrt(D)) #D^(-1/2)
Y_star = X_star @ Q @ D_inv_sqrt #Whitened Data

#Rotate counter-clockwise by theta radians

def Rotate_Matrix(theta):
    return np.array([
        [np.cos(theta),-np.sin(theta)],
        [np.sin(theta),np.cos(theta)]
    ])

#Kurtosis calculate function

def Kurtosis(theta):
    V=Rotate_Matrix(theta)
    S_candidate = Y_star @ V.T
    K= np.average(S_candidate**4,axis=0) - 3.0
    return np.sum(np.abs(K))

#return -Kurtosis so we use minimize_scalar <=> finding maximal kurtosis
def tmp(theta):
    return -Kurtosis(theta)

#Find optimal theta using scipy.optimize

res = minimize_scalar(tmp,bounds=(0, np.pi / 2), method='bounded')
opt_theta = res.x

# Shift opt_theta by -pi/2 to resolve ICA's inherent permutation and sign ambiguity.
# Because K(theta) has four equivalent maxima spaced by pi/2, this rotates the
# recovered signals to match the original order and phase of S1 and S2.

opt_theta = opt_theta - np.pi / 2

W = Rotate_Matrix(opt_theta) @ D_inv_sqrt @ Q_T #Unmixing matrix

S_rec = X_star @ W.T  # Recovered source signals (standardized)

if __name__ == "__main__":
    print(f"Optimal theta (shifted) = {opt_theta:.4f} rad ({np.degrees(opt_theta):.2f} deg)")
    print("Estimated unmixing matrix W:\n", np.round(W, 4))
    print("Product W @ A:\n", np.round(W @ A, 4))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.2))

    # Left: Recovered signal 1 vs Original source S1
    ax1.plot(t, S[:, 0], color='#2b4595', linestyle='--', linewidth=1.2, label='Original S1')
    ax1.plot(t, S_rec[:, 0], color='#d62728', linewidth=1.2, label='Recovered 1')
    ax1.set_title(r'$\hat{s}_1^*$', fontweight='bold')

    # Right: Recovered signal 2 vs Original source S2
    ax2.plot(t, S[:, 1], color='#2b4595', linestyle='--', linewidth=1.2, label='Original S2')
    ax2.plot(t, S_rec[:, 1], color='#d62728', linewidth=1.2, label='Recovered 2')
    ax2.set_title(r'$\hat{s}_2^*$', fontweight='bold')

    # Format axes
    for ax in (ax1, ax2):
        ax.set_xlim(0, 10)
        ax.set_ylim(-2, 2)
        ax.set_xticks([0, 5, 10])
        ax.set_yticks([-2, 0, 2])
        ax.set_xlabel('t-axis', fontweight='bold')
        ax.tick_params(direction='in', top=True, right=True, labelsize=10)
        for label in ax.get_xticklabels() + ax.get_yticklabels():
            label.set_fontweight('bold')
        ax.grid(True, color='lightgray', linewidth=0.7)
        ax.legend(loc='upper right', fontsize=8)

    plt.tight_layout()
    plt.show()