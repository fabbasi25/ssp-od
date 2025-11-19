import odlib
import numpy as np
from numpy import square
from math import cos,sqrt,sin,asin,acos,radians,degrees,pi
from odlib import newton_raphson, findQuadrant,convertangle_tohours,convertangle_tosexagesimaldegrees

# 1.056800055696425E+00
# 3.442331091905837E-01
# 2.241668443720558E+01
# 2.920747184220930E+02
# 1.953710800031785E+02
# 2458333.500000000
# 2458313.500000000
# 1.404194574056978E+02


data_file = open("od_lib/AbbasiOD4_input.txt")
data = data_file.readlines()
a = float(data[0])
ecc = float(data[1])
inc = radians(float(data[2]))
omega = radians(float(data[3]))
w = radians(float(data[4]))
t =float(data[5])
# Tp = float(data[6])
T = float(data[6])
MA = radians(float(data[7]))
earth_sun = np.array([[-6.573771267688896E-01],
                [7.092710772556782E-01],
                [3.074356445497992E-01]])
                

obl = radians(23.4392811112)
k = 0.017202098947
n = k / sqrt(a**3)

def ephemeris_generator(a,ecc,inc,omega,w,t,T,MA,n,earth_sun):
    print("MA = ", MA)
    M = n*(t-T)+MA
    Tp = t - (M*(a**1.5))/k
    E = newton_raphson(M,ecc,1e-12)
    print(M, E)
    r=np.array([[a*cos(E)-a*ecc],
            [a*sqrt(1-(ecc**2))*sin(E)],
            [0]])
    print(r)
    rot1_matrix=np.array([[cos(w),-sin(w),0],
                        [sin(w),cos(w),0],
                        [0,0,1]])
    rot2_matrix=np.array([[1,0,0],
                        [0,cos(inc),-sin(inc)],
                        [0,sin(inc),cos(inc)]])
    rot3_matrix=np.array([[cos(omega),-sin(omega),0],
                        [sin(omega),cos(omega),0],
                        [0,0,1]])
    r_ec = rot3_matrix @ rot2_matrix @ rot1_matrix @ r
    
    rot_obl = np.array([[1,0,0],
                    [0,cos(obl),-sin(obl)],
                    [0,sin(obl),cos(obl)]])

    r_eq = rot_obl @ r_ec
    print("r_eq",r_eq)
    rho = np.empty((3,1),float)
    for i in range(3):
        rho[i] = np.array(r_eq[i] + earth_sun[i])
    print("rho",rho)
    rhohat=np.empty((3,1),float)
    for i in range(3):
        rhohat[i] = np.array(rho[i]/np.linalg.norm(rho))
    print("rhohat",rhohat)
    dec = asin(rhohat[2])
    cos_ra = rhohat[0]/cos(dec)
    sin_ra = rhohat[1]/cos(dec)
    print("sincos", sin_ra, cos_ra)
    ra = findQuadrant(sin_ra,cos_ra)

    ra = degrees(ra)
    dec = degrees(dec)
    
    return ra,dec

ra,dec = ephemeris_generator(a,ecc,inc,omega,w,t,T,MA,n,earth_sun)
ra_true = "17 42 20.96"
dec_true = "+31 52 29.8"

convertangle_tohours(ra)
convertangle_tosexagesimaldegrees(dec)
# ra_true = convert_angle(ra_true,True)
# dec_true = convert_angle(dec_true,False)
# percent_error_ra = (ra-ra_true)/ra_true*100
# percent_error_dec = (dec-dec_true)/dec_true*100
print("*****************************************************")
print("     Actual Value       Calculated Value  Percent Error")
print("RA: ", ra_true,ra)
print("Dec: ",dec_true,dec)
print("******************************************************")