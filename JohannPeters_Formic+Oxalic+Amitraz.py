import matplotlib.pyplot as plt
import numpy as np
import math

# Solves a system of N coupled first order DEs of the form
#    y'_i(x1, x2, ..., xN) = F_i(t, y1, y2, ..., yN)
# with initial conditions y_i(0)=y0[0]. 
# F is a list of N functions. Each takes N inputs as the list [y1, y2, ..., yN].
# There are steps -many iterations each with step size h. 
def euler(F, y0, h, steps):
    if len(F) != len(y0):
        print("Error: Incompatible dimensions of F and y0")
    N = len(y0)
    
    results = [[0 for i in range(N + 1)] for i in range(steps + 1)]
    
    for i in range(N): # Initialize with inital value conditions
        results[0][i + 1] = y0[i]

    for i in range(steps):
        results[i + 1][0] = results[i][0] + h
        for j in range(N):
            results[i + 1][j + 1] = results[i][j + 1] + h * F[j](results[i]) #Obtaining first order approx. for y_j

    return results

# R.H.S. of Equation 1
def F_B(L):
    B = L[1]
    V = L[2]
    K = math.log(2)
    if( B <= 0):
        return 0
    return 297*math.log(B) - 2107 - K*52.8**(-1)*(B-V)-K*24.8**(-1)*V

#R.H.S. of Equation 3
K3 = -1*math.log(0.2)/42
t0_Amitraz = 130 #August 16th
K2 = -1*math.log(0.12)
t0_Oxalic = 172 #September 20th
K1 = -1*math.log(0.3)/3
t1 = 61 #June 1
t2 = 91 #July 1
t3 = 122 #August 1
def F_V(L):
    B = L[1]
    V = L[2]
    K = math.log(2)
    if (t0_Amitraz <= L[0]) and (L[0] <= t0_Amitraz + 42):
        return -1*K3*L[2]
    elif (t0_Oxalic <= L[0]) and (L[0] <= t0_Oxalic + 1):
        return -1*K2*L[2]
    elif (t1 <= L[0]) and (L[0] <= t1 + 3):
        return -1*K1*L[2]
    elif (t2 <= L[0]) and (L[0] <= t2 + 3):
        return -1*K1*L[2]
    elif (t3 <= L[0]) and (L[0] <= t3 + 3):
        return -1*K1*L[2]
    return (1.3/float(19))*min([V,B]) - K*27**(-1)*V

def plot(results):
    N = len(results[0]) - 1
    steps = len(results) - 1
    tpoints = np.array([results[i][0] for i in range(steps + 1)])
    Bpoints = np.array([results[i][1] for i in range(steps + 1)])
    Vpoints = np.array([results[i][2] for i in range(steps + 1)])
    VBpoints = np.array([float(12*results[i][1])/100 for i in range(steps + 1)])
    plt.plot(tpoints, Bpoints, label = "B")
    plt.plot(tpoints, Vpoints, label = "V")
    plt.plot(tpoints, VBpoints, label = "12*B/100")
    plt.xlabel("Time t (days)")
    plt.ylabel("Population")
    plt.title("Formic+Oxalic+Amitraz")
    plt.legend()
    plt.show()

res = euler([F_B, F_V],[20000,66],0.01,17300)
plot(res)
