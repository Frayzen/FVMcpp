import numpy as np
import matplotlib.pyplot as plt

filename = "solution.dat"

# Read header
with open(filename) as f:
    header = f.readline().lstrip("#").split()

# Read data
data = np.loadtxt(filename, comments="#")

x = data[:, 0]

for i, name in enumerate(header[1:], start=1):
    plt.plot(x, data[:, i], label=name)

plt.xlabel("x")
plt.ylabel("u")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()
