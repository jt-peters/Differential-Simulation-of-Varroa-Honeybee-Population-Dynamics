import EulerMethod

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
t0 = 130 #August 16th
def F_V(L):
    B = L[1]
    V = L[2]
    K = math.log(2)
    if (t0 <= L[0]) and (L[0] <= t0 + 42):
        return -1*K3*L[2]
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
    plt.title("Amitraz")
    plt.legend()
    plt.show()

res = euler([F_B, F_V],[20000,66],0.01,17300)
plot(res)
