## Author : SAI BALACHANDAR 
'''
Simulation of a Vibrating String using the Finite Difference Method (FDM).

This script numerically solves the classical 1-D wave equation:

    ∂²u/∂t² = c² ∂²u/∂x²

which describes the transverse vibration of a stretched string.
The solution is obtained using a central-difference approximation for both
time and spatial derivatives.

                                                               ****** Refer the Demo Video attached in the repository (Demonstration_Video_of_Vibration of string.Mp4) to refer the how this code works.....

Initial Condition:
    The string is pulled upward at 1/3 of its length and released from rest.

Numerical Method:
    - Decomposed using central-difference scheme finite difference method.
    - Spatial domain discretized using uniform grid spacing (Steps)
    - Fixed boundary conditions at both ends (u(0,t) = u(L,t) = 0)
    - damping term (gamma) included for stability and decay

Visualization:
    The motion of the string is animated in real-time using matplotlib.

'''
import matplotlib.pyplot as plt

string_length=1 
Steps = 0.01 # mesh grid spacing 
gamma = 0.05  # Damping Co-efficient
grid=[] # mesh grid data container

for i in range (int(string_length/Steps)+1):
    grid.append(0)

def linspace(st,stp,spacings):
    steps= (stp - st )/spacings
    return [(st + i*steps) for i in range(spacings)]

slope = len(grid)//6    # Point in the grid where the string is streched.

grid[:slope]= linspace(0,0.3,slope+1)
grid[slope:]= linspace(0.3,0,len(grid)- slope )

grid[0] = grid[-1] = 0

Progress_Pos =grid.copy()  # u ^ n-1
Initial_Pos = grid.copy()  # u ^ n
Final_Pos = grid.copy()    # u ^ n+1


dt = 0.005  # time Step

# ---- Animation Setup ----
plt.ion()
fig, ax = plt.subplots()
x = [i*Steps for i in range(len(grid))]
line, = ax.plot(x, Initial_Pos)
ax.set_ylim(-1.2, 1.2)
ax.set_xlabel("Position")
ax.set_ylabel("Displacement")
ax.set_title("String Vibration Animation")

# ---- Simulation + Animation Loop ----
for i in range(15000):
    a = (0.5 * dt / Steps)**2

    for k in range(1, len(grid)-1):
        Final_Pos[k] = ((2 - gamma*dt)*Initial_Pos[k]
                        + (gamma*dt - 1)*Progress_Pos[k]
                        + a * (Initial_Pos[k-1] - 2*Initial_Pos[k] + Initial_Pos[k+1]))  # differencial Equation  of vibration of string in central-difference scheme numerical method..

    Final_Pos[0] = Final_Pos[-1] = 0

    # update for next step
    Progress_Pos, Initial_Pos = Initial_Pos, Final_Pos
    Final_Pos = grid.copy()

    # ---- Update Animation ----
    if i % 5 == 0:             # update every 5 steps (faster)
        line.set_ydata(Initial_Pos)
        plt.pause(0.00999)

plt.ioff()
plt.show()
