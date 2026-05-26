import numpy as np
import matplotlib.pyplot as plt

H = np.loadtxt("bathymetry.txt")
print(H.shape)

u  = np.zeros(H.shape)
v  = np.zeros(H.shape)
zeta = np.zeros(H.shape)
print(u.shape, v.shape, zeta.shape)

nsteps = 50
dt = 0.1
dx = 1
dy = 1
g = 9.81 


Ux = np.zeros(u.shape)
Vy = np.zeros(v.shape)
Zx = np.zeros(zeta.shape)
Zy = np.zeros(zeta.shape)
ny,nx = H.shape

u_t = np.zeros(u.shape)
v_t = np.zeros(v.shape)
zeta_t = np.zeros(zeta.shape)


for n in range(nsteps):
    # 1 - Spatial derivatives

    for i in range(1, ny - 1):
        for j in range(1, nx - 1):
           Ux[i, j] = (u[i, j + 1] - u[i, j - 1]) / (2 * dx)
           Vy[i, j] = (v[i + 1, j] - v[i - 1, j]) / (2 * dy)

           Zx[i, j] = (zeta[i, j + 1] - zeta[i, j - 1]) / (2 * dx)
           Zy[i, j] = (zeta[i + 1, j] - zeta[i - 1, j]) / (2 * dy)

    #2 - Time derivatives  - for u and v
    for i in range(1, ny - 1):
        for j in range(1, nx - 1):
            u_t[i, j] = -g* H[i, j]* Zx[i, j]                  #eq 1 without other coeff
            v_t[i, j] = -g* H[i, j]* Zy[i, j]                  #eq 2 without other coeff
            zeta_t[i, j] = -(Ux[i, j] + Vy[i, j])  #eq 3 without other coeff

    #3 forward euler        
    for i in range(1, ny - 1):
        for j in range(1, nx - 1):
            u[i, j] = u[i, j] + dt * u_t[i, j]
            v[i, j] = v[i, j] + dt * v_t[i, j]
            zeta[i, j] = zeta[i, j] + dt * zeta_t[i, j]

  
    plt.imshow(zeta)
    plt.colorbar()
    plt.contourf(zeta)
    plt.show()
