import matplotlib.pyplot as plt

x_pts = [2**x for x in range(1, 11)]

rec_pts = []
stras_pts = []

f = open("../Results/results.txt", "r")

for line in f:
    line = line.strip()
    if line.startswith("Rec"):
        rec_pts.append(float(line.split()[2].strip()))
    elif line.startswith("Stras"):
        stras_pts.append(float(line.split()[2].strip()))

f.close()

print(x_pts)
print(rec_pts)
print(stras_pts)

plt.plot(x_pts, rec_pts)
plt.plot(x_pts, stras_pts, "-.")

plt.xlabel("Matrix Dimensions")
plt.ylabel("Time (seconds)")
plt.title("Recursive vs Strassens Algorithm")

plt.show()
