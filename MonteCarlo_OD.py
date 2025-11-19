import math as m
from math import sin, cos, tan, asin, acos, radians, degrees, pi
import odlib
from odlib import convertangle_todegrees, SEL, fg_first, fg_fourthorder, fg_thirdorder, fg_functions, percent_error, st_dev, sdom
import numpy as np
from numpy import array, linalg, sqrt, square, dot, cross

k = 0.017202098947 #Gaussian gravitational constant  
cAU = 173.144632674240 #speed of light in au/(mean solar)day  
eps = radians(23.4366) #Earth's obliquity

# a = semi-major axis
# ecc = eccentricity
# inc = inclination
# omega = longitude of ascending node
# w = argument of perihelion
# Tp = time of last perihelion passage
# M = mean anomaly at July 25, 16 UTC
# P = period
# n = mean angular motion

# N is number of iterations for MC
N = 10000

# actual orbital elements values
actual_a = 2.1847
actual_ecc = 0.5631
actual_inc = 18.6776
actual_omega = 270.5805
actual_w = 280.48
actual_mean_anomaly = 25.042

# obliquity matrix
rot_obl = np.array([[1,0,0],
                    [0,cos(eps),-sin(eps)],
                    [0,sin(eps),cos(eps)]])

# read data from file
data_file = open("od_lib/2011JT9.txt")
data = data_file.readlines()

# to separate all the terms in data
for a in range(len(data)):
    line = data[a]
    newline=line.split(" ")
    data[a]=list(newline)

# Julian dates of observations
to1 = float(data[1][0])
to2 = float(data[2][0])
to3 = float(data[3][0])

# sun vector
Sun1 = array([float(data[1][3]), float(data[1][4]), float(data[1][5])])
Sun2 = array([float(data[2][3]), float(data[2][4]), float(data[2][5])])
Sun3 = array([float(data[3][3]), float(data[3][4]), float(data[3][5])])

# times in gaussian
tau3 = k*(to3 - to2)
tau1 = k*(to1 - to2)
tau  = k*(to3 - to1) 
taus = array([tau1, tau3, tau])

# right ascensions of observations
ra1 = data[1][1]
ra2 = data[2][1]
ra3 = data[3][1]
# rms_ra1 = data[0][6] 
# rms_ra2 = data[1][6] 
# rms_ra3 = data[3][6] 
rms_ra1 = 0.0000602330060146114
rms_ra2 = 0.0000821286701671111
rms_ra3 = 0.000157877048366748

# declinations of observations
dec1 = data[1][2]
dec2 = data[2][2]
dec3 = data[3][2]
# rms_dec1 = data[0][7]
# rms_dec2 = data[1][7]
# rms_dec3 = data[3][7]
rms_dec1 = 0.00012483523293687
rms_dec2 = 0.0000601632659392922
rms_dec3 = 0.000141427050770589

# ra and dec in degrees
ra1 = convertangle_todegrees(ra1, True)
ra2 = convertangle_todegrees(ra2, True)
ra3 = convertangle_todegrees(ra3, True)
dec1 = convertangle_todegrees(dec1, False)
dec2 = convertangle_todegrees(dec2, False)
dec3 = convertangle_todegrees(dec3, False)

# get slightly tweaked ra and dec values 
ra1_array = np.random.normal(ra1, rms_ra1, N)
ra2_array = np.random.normal(ra2, rms_ra2, N)
ra3_array = np.random.normal(ra3, rms_ra3, N)
dec1_array = np.random.normal(dec1, rms_dec1, N)
dec2_array = np.random.normal(dec2, rms_dec2, N)
dec3_array = np.random.normal(dec3, rms_dec3, N)

# initialize sum variables
count = 0
a_sum = 0 
ecc_sum = 0
inc_sum = 0
omega_sum = 0
w_sum = 0 
P_sum = 0
mean_anomaly_sum = 0
Tp_sum = 0
M_sum = 0

# initialize orbital elements lists
a_values = []
ecc_values = []
inc_values = []
omega_values = []
w_values = []
mean_anomaly_values = []

# flag for f and g functions
flag = "3"

for i in range(N):
    print(i)
    # get values of ra and dec
    ra1 = radians(ra1_array[i])
    ra2 = radians(ra2_array[i])
    ra3 = radians(ra3_array[i])
    dec1 = radians(dec1_array[i])
    dec2 = radians(dec2_array[i])
    dec3 = radians(dec3_array[i])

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
    for i in range(0,3):
        if rhos[i]>=0:
            r2_mag = float(roots[i])
    # index = int(input())
   

   

    # get first value for f and g 
    f1, g1 = fg_first(taus[0], r2_mag)
    f3, g3 = fg_first(taus[1], r2_mag)

    # get first values for c1 and c3
    c2 = -1
    c1 = g3 / ((f1*g3) - (g1*f3))
    c3 = -g1 / ((f1*g3) - (g1*f3))

    # get scalar ranges
    rho_mag1 = ((c1*D11) + (c2*D12) + (c3*D13)) / (c1*D0)
    rho_mag2 = ((c1*D21) + (c2*D22) + (c3*D23)) / (c2*D0)
    rho_mag3 = ((c1*D31) + (c2*D32) + (c3*D33)) / (c3*D0)
    rho_values = [rhos[1], rho_mag2] 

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

    # set flag for working
    working = False 

    while abs(rho_values[i-1]-rho_values[i])>1e-14 and i<100:
        # correct for light travel time
        t1 = to1 - rho_mag1/cAU
        t2 = to2 - rho_mag2/cAU
        t3 = to3 - rho_mag3/cAU

        # update taus 
        tau3 = k*(t3 - t2)
        tau1 = k*(t1 - t2)
        tau  = k*(t3 - t1) 

        # update r2 and r2dot
        r2_guess = (r2)
        r2dot_guess = (r2dot)
        
        # get f and g 
        if flag == "1":
            f1, g1 = fg_fourthorder(tau1, r2_guess, r2dot_guess)
            f3, g3 = fg_fourthorder(tau3, r2_guess, r2dot_guess)
        elif flag == "2":
            f1, g1 = fg_thirdorder(tau1, r2_guess, r2dot_guess)
            f3, g3 = fg_thirdorder(tau3, r2_guess, r2dot_guess)
        elif flag == "3":
            f1, g1 = fg_functions(tau1, r2_guess, r2dot_guess)
            f3, g3 = fg_functions(tau3, r2_guess, r2dot_guess)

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
        
    if i < 100:
        working = True 
        print(i , "works")
        r1 = linalg.inv(rot_obl) @ r1
        r2 = linalg.inv(rot_obl) @ r2
        r3 = linalg.inv(rot_obl) @ r3

        # get d values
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
        P = 2*pi/n/365

        mean_anomaly, Tp, eccentric_anomaly = odlib.mean_anomaly(r2, r2dot, h, r2_mag, r2dot_mag, h_mag, t2, a, ecc, k, true_anomaly)

        JD = 2457933.82647
        M = n*(JD - t2) + mean_anomaly 
        
        # append values to lists 
        a_values.append(a)
        ecc_values.append(ecc)
        inc_values.append(degrees(inc))
        omega_values.append(degrees(omega))
        w_values.append(degrees(w))
        mean_anomaly_values.append(degrees(mean_anomaly))


        # increment sums
        a_sum = a_sum + a
        ecc_sum = ecc_sum +ecc
        inc_sum = inc_sum +inc
        omega_sum = omega_sum + omega
        w_sum = w_sum + w
        P_sum = P_sum + P
        mean_anomaly_sum = mean_anomaly_sum + mean_anomaly
        Tp_sum = Tp_sum + Tp
        M_sum = M_sum + M
        count+=1
    else:
        print("does not work")

N = count

# calculate averages
a = a_sum/count
ecc = ecc_sum/count
inc = degrees(inc_sum/count)
omega = degrees(omega_sum/count)
w = degrees(w_sum/count)
P = P_sum/count
mean_anomaly = degrees(mean_anomaly_sum/count)
Tp = Tp_sum/count
M = degrees(M_sum/count)

# percent errors 
error_a = percent_error(actual_a, a)
error_ecc = percent_error(actual_ecc, ecc)
error_inc = percent_error(actual_inc, inc)
error_omega = percent_error(actual_omega, omega)
error_w = percent_error(actual_w, w)
error_mean_anomaly = percent_error(actual_mean_anomaly, mean_anomaly)

# standard deviations
sd_a = st_dev(N, a, a_values)
sd_ecc = st_dev(N, ecc, ecc_values)
sd_inc = st_dev(N, inc, inc_values)
sd_omega = st_dev(N, omega, omega_values)
sd_w = st_dev(N, w, w_values)
sd_mean_anomaly = st_dev(N, mean_anomaly, mean_anomaly_values)

# sdom
sdom_a = sdom(sd_a, N)
sdom_ecc = sdom(sd_ecc, N)
sdom_inc = sdom(sd_inc, N)
sdom_omega = sdom(sd_omega, N)
sdom_w = sdom(sd_w, N)
sdom_mean_anomaly = sdom(sd_mean_anomaly, N)

# print orbital elements
print("********************************")
print("Calculated Value|Expected Value|Percent Error|Standard Deviation|SDOM")
print("SemiMajor Axis")
print(a, actual_a, error_a, sd_a, sdom_a)
print("Eccentricity")
print(ecc, actual_ecc, error_ecc, sd_ecc, sdom_ecc)
print("Inclination")
print(inc, actual_inc, error_inc, sd_inc, sdom_inc)
print("Longitude of Ascending Node")
print(omega, actual_omega, error_omega, sd_omega, sdom_omega)
print("Argument of Perihelion")
print(w, actual_w, error_w, sd_w, sdom_w)   
print("Mean Anomaly")
print(mean_anomaly, actual_mean_anomaly, error_mean_anomaly, sd_mean_anomaly, sdom_mean_anomaly)    
print("Time of Perihelion Passage")
print(Tp)