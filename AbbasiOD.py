import math as m
from math import sin, cos, tan, asin, acos, radians, degrees, pi
import odlib
from odlib import convertangle_todegrees,percent_error, SEL, fg_first, fg_fourthorder, fg_thirdorder, fg_functions, convert_togaussian_time
import numpy as np
from numpy import array, linalg, sqrt, square, dot, cross

# a = semi-major axis
# ecc = eccentricity
# inc = inclination
# omega = longitude of ascending node
# w = argument of perihelion
# Tp = time pf last perihelion passage
# M = mean anomaly at July 25, 16 UTC
# P = period
# n = mean angular motion

k = 0.01720209895 #Gaussian gravitational constant  
cAU = 173.144632674240 #speed of light in au/(mean solar)day  
eps = radians(23.4366) #Earth's obliquity

# obliquity matrix
rot_obl = np.array([[1,0,0],
                    [0,cos(eps),-sin(eps)],
                    [0,sin(eps),cos(eps)]])

data_file = open("2011JT9.txt")
data = data_file.readlines()

# to separate all the terms in data
for a in range(len(data)):
    line = data[a]
    newline=line.split(" ")
    data[a]=list(newline)

# ask user for the observations:
obs = input("Which observations do you want to use (enter as 1,2,3 etc. no spaces)")
obs = obs.split(",")

# Julian dates of observations
to1 = float(data[int(obs[0])-1][0])
to2 = float(data[int(obs[1])-1][0])
to3 = float(data[int(obs[2])-1][0])

# sun vector
Sun1 = array([float(data[int(obs[0])-1][3]), float(data[int(obs[0])-1][4]), float(data[int(obs[0])-1][5])])
Sun2 = array([float(data[int(obs[1])-1][3]), float(data[int(obs[1])-1][4]), float(data[int(obs[1])-1][5])])
Sun3 = array([float(data[int(obs[2])-1][3]), float(data[int(obs[2])-1][4]), float(data[int(obs[2])-1][5])])

# times in gaussian
tau3 = k*(to3 - to2)
tau1 = k*(to1 - to2)
tau  = k*(to3 - to1) 
taus = array([tau1, tau3, tau])

# right ascensions of observations
ra1 = data[int(obs[0])-1][1]
ra2 = data[int(obs[1])-1][1]
ra3 = data[int(obs[2])-1][1]
# declinations of observations
dec1 = data[int(obs[0])-1][2]
dec2 = data[int(obs[1])-1][2]
dec3 = data[int(obs[2])-1][2]

# ra and dec in degrees
ra1 = convertangle_todegrees(ra1, True)
ra2 = convertangle_todegrees(ra2, True)
ra3 = convertangle_todegrees(ra3, True)
dec1 = convertangle_todegrees(dec1, False)
dec2 = convertangle_todegrees(dec2, False)
dec3 = convertangle_todegrees(dec3, False)

# ra and dec in radians
ra1 = radians(ra1)
ra2 = radians(ra2)
ra3 = radians(ra3)
dec1 = radians(dec1)
dec2 = radians(dec2)
dec3 = radians(dec3)

# flag for f and g functions
flag = "3"

# get rhohat vectors
rhohat1 = array([cos(ra1)*cos(dec1), sin(ra1)*cos(dec1), sin(dec1)])
rhohat2 = array([cos(ra2)*cos(dec2), sin(ra2)*cos(dec2), sin(dec2)])
rhohat3 = array([cos(ra3)*cos(dec3), sin(ra3)*cos(dec3), sin(dec3)])

# get value of Ds
D0  = dot(rhohat1, cross(rhohat2, rhohat3))
D11 = dot(cross(Sun1, rhohat2), rhohat3)
D12 = dot(cross(Sun2, rhohat2), rhohat3)
D13 = dot(cross(Sun3, rhohat2), rhohat3)
D21 = dot(cross(rhohat1, Sun1), rhohat3)
D22 = dot(cross(rhohat1, Sun2), rhohat3)
D23 = dot(cross(rhohat1, Sun3), rhohat3)
D31 = dot(rhohat1, cross(rhohat2, Sun1))
D32 = dot(rhohat1, cross(rhohat2, Sun2))
D33 = dot(rhohat1, cross(rhohat2, Sun3))
Ds = array([D0, D21, D22, D23])

# get first value for r 
roots, rhos = array(SEL(taus,Sun2,rhohat2,Ds))

print("Which positive SEL root do you want to use:")
print("   Roots             ", 'Corresponding Ranges' )
print("1.",roots[0], rhos[0])
print("2.",roots[1], rhos[1])
print("3.",roots[2], rhos[2])
index = int(input())


r2_mag = float(roots[index-1])

# get first value for f and g 
f1, g1 = fg_first(tau1, r2_mag)
f3, g3 = fg_first(tau3, r2_mag)

# get first values for c1 and c3
c2 = -1
c1 = g3 / ((f1*g3) - (g1*f3))
c3 = -g1 / ((f1*g3) - (g1*f3))

# get scalar ranges
rho_mag1 = ((c1*D11) + (c2*D12) + (c3*D13)) / (c1*D0)
rho_mag2 = ((c1*D21) + (c2*D22) + (c3*D23)) / (c2*D0)
rho_mag3 = ((c1*D31) + (c2*D32) + (c3*D33)) / (c3*D0)
rho_values = [rhos[index-1], rho_mag2] 

# get range vectors
rho1 = rho_mag1 * rhohat1
rho2 = rho_mag2 * rhohat2
rho3 = rho_mag3 * rhohat3

# get position vectors
r1 = rho1 - Sun1
r2 = rho2 - Sun2
r3 = rho3 - Sun3

# get d1 and d3
d1 = -f3 / ((f1*g3) - (g1*f3))
d3 = f1 / ((f1*g3) - (g1*f3))

# get central velocity vector
r2dot = d1*r1 + d3*r3

# iteration counter
i = 1

while abs(rho_values[i-1]-rho_values[i])>1e-14:
    # correct for light travel time
    t1 = to1 - rho_mag1/cAU
    t2 = to2 - rho_mag2/cAU
    t3 = to3 - rho_mag3/cAU
    
    # update taus 
    tau3 = k*(t3 - t2)
    tau1 = k*(t1 - t2)
    tau  = k*(t3 - t1) 
    
    # update r2 and r2dot
    r2_guess = np.copy(r2)
    r2dot_guess = np.copy(r2dot)
    
    # get f and g 
    if flag == "1":
        f1, g1 = fg_fourthorder(tau1, r2, r2dot)
        f3, g3 = fg_fourthorder(tau3, r2, r2dot)
    elif flag == "2":
        f1, g1 = fg_thirdorder(tau1, r2, r2dot)
        f3, g3 = fg_thirdorder(tau3, r2, r2dot)
    elif flag == "3":
        f1, g1 = fg_functions(tau1, r2, r2dot)
        f3, g3 = fg_functions(tau3, r2, r2dot)

    # get values of c1 and c3
    c1 = g3 / (f1*g3 - g1*f3)
    c3 = -g1 / (f1*g3 - g1*f3)

    # get scalar ranges
    rho_mag1 = ((c1*D11) + (c2*D12) + (c3*D13)) / (c1*D0)
    rho_mag2 = ((c1*D21) + (c2*D22) + (c3*D23)) / (c2*D0)
    rho_mag3 = ((c1*D31) + (c2*D32) + (c3*D33)) / (c3*D0)
    rho_values.append(rho_mag2)

    # get range vectors
    rho1 = rho_mag1 * rhohat1
    rho2 = rho_mag2 * rhohat2
    rho3 = rho_mag3 * rhohat3
    
    # get position vectors
    r1 = rho1 - Sun1
    r2 = rho2 - Sun2
    r3 = rho3 - Sun3

    # increase iteration number
    i+=1
   
   
# rotate position vectors 
r1 = linalg.inv(rot_obl) @ r1
r2 = linalg.inv(rot_obl) @ r2
r3 = linalg.inv(rot_obl) @ r3

# get d1 and d3
d1 = -f3 / (f1*g3 - g1*f3)
d3 = f1 / (f1*g3 - g1*f3)

# get central velocity vector
r2dot = d1*r1 + d3*r3

# correct for light travel time
t1 = to1 - rho_mag1/cAU
t2 = to2 - rho_mag2/cAU
t3 = to3 - rho_mag3/cAU

# update taus 
tau3 = k*(t3 - t2)
tau1 = k*(t1 - t2)
tau  = k*(t3 - t1) 

# getting r2 and r2dot magnitudes
r2_mag = linalg.norm(r2)
r2dot_mag = linalg.norm(r2dot)

# getting angular momentum
h = cross(r2, r2dot)
h_mag = linalg.norm(h)

# getting orbital elements
a = odlib.a(r2_mag,r2dot_mag**2)
ecc = odlib.ecc(h_mag, a)
inc = odlib.inc(h)
omega = odlib.omega(h, h_mag, inc)
w, true_anomaly = odlib.w(r2, r2dot, r2_mag, omega, inc, a, ecc, h_mag)

n = k/(a**3)**0.5
P = 2*pi/n/365.256385

mean_anomaly, Tp, eccentric_anomaly = odlib.mean_anomaly(r2, r2dot, h, r2_mag, r2dot_mag, h_mag, t2, a, ecc, k, true_anomaly)

JD = 2459056.16667

M = (n*(JD - t2)) + mean_anomaly
M = M % (2*pi)

# print orbital elements
print("*********************************")
print("ASTEROID DATA:")
print("Position Vector: ", r2, " = ", r2_mag, " AU")
print("Velocity Vector: ", r2dot, " = ", r2dot_mag*k, "AU/day")
print("Range of Asteroid: ", rho_mag2)
print("ORBITAL ELEMENTS:")
print("SemiMajor Axis")
print(a)
print("Eccentricity")
print(ecc)
print("Inclination")
print(degrees(inc))
print("Longitude of Ascending Node")
print(degrees(omega))
print("Argument of Perihelion")
print(degrees(w))   
print("Mean Anomaly")
print(degrees(mean_anomaly))    
print("Time of Perihelion Passage")
print(Tp)
print("Mean Anomaly at July 25, 2020 16:00 UTC")
print(degrees(M))
print("***************************")