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
