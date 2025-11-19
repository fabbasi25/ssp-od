import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from numpy import sqrt,square,dot,cross
import vpython as vp
from vpython import sphere
import math
from math import sin,cos,radians,degrees,pi

                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ #
                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ #
                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ #
                # ╔═══╦═══╦══╗╔══╦════╗╔═══╦═══╦════╦═══╦═══╦═╗╔═╦══╦═╗░╔╦═══╦════╦══╦═══╦═╗░╔╗ #
                # ║╔═╗║╔═╗║╔╗║╚╣╠╣╔╗╔╗║╚╗╔╗║╔══╣╔╗╔╗║╔══╣╔═╗║║╚╝║╠╣╠╣║╚╗║║╔═╗║╔╗╔╗╠╣╠╣╔═╗║║╚╗║║ #
                # ║║░║║╚═╝║╚╝╚╗║║╚╝║║╚╝░║║║║╚══╬╝║║╚╣╚══╣╚═╝║╔╗╔╗║║║║╔╗╚╝║║░║╠╝║║╚╝║║║║░║║╔╗╚╝║ #
                # ║║░║║╔╗╔╣╔═╗║║║░░║║░░░║║║║╔══╝░║║░║╔══╣╔╗╔╣║║║║║║║║║╚╗║║╚═╝║░║║░░║║║║░║║║╚╗║║ #
                # ║╚═╝║║║╚╣╚═╝╠╣╠╗░║║░░╔╝╚╝║╚══╗░║║░║╚══╣║║╚╣║║║║╠╣╠╣║░║║║╔═╗║░║║░╔╣╠╣╚═╝║║░║║║ #
                # ╚═══╩╝╚═╩═══╩══╝░╚╝░░╚═══╩═══╝░╚╝░╚═══╩╝╚═╩╝╚╝╚╩══╩╝░╚═╩╝░╚╝░╚╝░╚══╩═══╩╝░╚═╝ #
                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ #
                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ # 
                # ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░ #

def fill_arrays(input_list,output_array,columns,startval):
    a=0
    for i in range(startval-1,columns,4):
        for j in range(0,3,1):
            output_array[a,j]=float(input_list[i][j])
        a=a+1
    return output_array

def cross_product(result_vector,vector1,vector2):
    result_vector[0]=(vector1[1]*vector2[2])-(vector1[2]*vector2[1])
    result_vector[1]=(vector1[2]*vector2[0])-(vector1[0]*vector2[2])
    result_vector[2]=(vector1[0]*vector2[1])-(vector1[1]*vector2[0])
    return result_vector

def get_datafrom_file(filename):
    import numpy as np
    data_file=open(filename)
    data_lines=data_file.readlines()
    data_in=np.genfromtxt(filename,str,"#","/n")
    N,=data_in.shape
    for a in range(len(data_lines)):
    # to separate all the terms in datalines
        line = data_lines[a]
        newline=line.split(" ")
        data_lines[a]=list(newline)
    return data_lines,N

def convert_togaussian_time(array):
    array=array/0.017202098947
    return(array)  

def findrequired_observation(data_lines):
    linenumber=0
    for n in range(0,len(data_lines),4):
        # find the line number for required observation
        if data_lines[n][3]=="2018-Jul-14" and data_lines[n][4]=="00:00:00.0000":
            linenumber=int((n+4)/4)
    return linenumber

def findJulianTime(data_lines):
    linenumber=0
    for n in range(0,len(data_lines),4):
        # find the line number for required observation
        if data_lines[n][3]=="2018-Jul-14" and data_lines[n][4]=="00:00:00.0000":
            julian_date=data_lines[n][0]
    return julian_date

def findQuadrant(sine, cosine):
    from math import asin,acos,pi
    if cosine > 0 and sine > 0: #1
        return asin(sine)

    if cosine < 0 and sine > 0: #2
        return acos(cosine)

    if cosine < 0 and sine < 0: #3
        return pi - asin(sine)

    if cosine > 0 and sine < 0: #4
        return 2*pi + asin(sine)
    if sine==0 and cosine==1:
        return float(0)
    if sine==1 and cosine==0:
        return(float(pi/2))
    if sine==0 and cosine==-1:
        return(float(pi))

def calculate_h(h,position,velocity,N,linenumber,printCommand):
    import numpy as np
    import math
    import odlib
    from odlib import fill_arrays, cross_product
    h=cross_product(h,position,velocity,int(N/4))
    sum_h=np.empty((1,3),float)
    avg_h=np.empty((1,3),float)
    for i in range(0,int(N/4)):
        sum_h[0,0]=sum_h[0,0]+h[i,0]
        sum_h[0,1]=sum_h[0,1]+h[i,1]
        sum_h[0,2]=sum_h[0,2]+h[i,2]
    avg_h[0,0]=sum_h[0,0]/(int(N/4))
    avg_h[0,1]=sum_h[0,1]/(int(N/4))
    avg_h[0,2]=sum_h[0,2]/(int(N/4))
    if printCommand==True:
        print("**************************")
        print("Average Angular Momentum:")
        print("**************************")
        print(format(avg_h[0,0],".6f"))
        print(format(avg_h[0,1],".6f"))
        print(format(avg_h[0,2],".6f"))
        print("**************************")
        print("Angular Momentum at 00:00:00 UTC, July-14-2018")
        print("**************************")
        print(format(h[int(linenumber),0],".6f"))
        print(format(h[int(linenumber),1],".6f"))
        print(format(h[int(linenumber),2],".6f"))
    return([h[linenumber,0],h[linenumber,1],h[linenumber,2]])

def a(r_mag,v_mag_square):
    a=1/((2/r_mag)-v_mag_square)
    return a

def ecc(h_mag,a):
    from math import sqrt
    from numpy import square
    ecc=sqrt(1-(square(h_mag)/a))
    return ecc

def inc(h):
    from numpy import square
    from math import atan,sqrt
    inc=atan(sqrt(square(h[0])+square(h[1]))/h[2])
    return inc

def omega(h,h_mag,inc):
    from odlib import findQuadrant
    from math import sin,cos
    cos_omega=-h[1]/(h_mag*sin(inc))
    sin_omega=h[0]/(h_mag*sin(inc))
    omega=findQuadrant(sin_omega,cos_omega)
    return omega

def w(r, v, r_mag, omega, inc, a, ecc, h_mag):
    import numpy as np
    from math import pi,cos,sin
    from odlib import findQuadrant
    from numpy import square , sqrt
    cosU=((r[0]*cos(omega))+(r[1]*sin(omega)))/r_mag
    sinU=r[2]/(r_mag*sin(inc))
    U=findQuadrant(sinU,cosU)
    sin_true_anomaly=(a*(1-square(ecc)))/(ecc*h_mag)*(np.dot(r,v))/r_mag
    cos_true_anomaly=1/ecc*((a*(1-square(ecc))/r_mag)-1)
    true_anomaly=findQuadrant(sin_true_anomaly,cos_true_anomaly)
    w=float(U)-float(true_anomaly)
    if w<0 or w>(2*pi):
        w=w%(2*pi)
    return w,true_anomaly

def test_case(a,ecc,inc,omega,w,true_anomaly,mean_anomaly,timeopp):
    expected_a= 1.056800057440451E+00
    expected_ecc= 3.442331151611204E-01
    expected_inc= 2.515524946767665E+01
    expected_long=  2.362379850093818E+02
    expected_perihelion=2.555046043539150E+02
    expected_true_anomaly=1.589559281048045E+02
    expected_mean_anomaly=1.404194630208429E+02
    expected_topp=2458158.720843222924
    error_sma=(abs(expected_a-a)/expected_a)*100
    error_ecc=(abs(expected_ecc-ecc)/expected_ecc)*100
    error_inc=(abs(expected_inc-inc)/expected_inc)*100
    error_long=(abs(expected_long-omega)/expected_long)*100
    error_peri=(abs(expected_perihelion-w)/expected_perihelion)*100
    error_ma_n=(abs(expected_mean_anomaly-mean_anomaly)/expected_mean_anomaly)*100
    error_true_an=(abs(expected_true_anomaly-true_anomaly)/expected_true_anomaly)*100
    error_topp=(abs(expected_topp-timeopp)/expected_topp)*100
    print("Calculated Value", "  Expected Value    Percent Error")
    print("SemiMajor Axis")
    print(a,expected_a,error_sma)
    print("Eccentricity")
    print(ecc,expected_ecc,error_ecc)
    print("Inclination")
    print(inc,expected_inc,error_inc)
    print("Longitude of Ascending Node")
    print(omega,expected_long,error_long)
    print("Argument of Perihelion")
    print(w,expected_perihelion,error_peri)   
    print("Mean Anomaly")
    print(mean_anomaly,expected_mean_anomaly,error_ma_n)   
    print("True Anomaly")
    print(true_anomaly,expected_true_anomaly,error_true_an)   
    print("Time of Perihelion Passage")
    print(timeopp,expected_topp,error_topp)

def findCentroid(fits_file, target_x, target_y, radius):
    image_file=open(fits_file)
    image_data=np.array(fits.getdata(fits_file))
    pixelsum=0
    pixelmultiplied_x=0
    pixelmultiplied_y=0
    pixel_count=0
    # pixelsum is the sum of all the counts in the image
    # pixelmultiplied_* is the sum of all the pixel values multiplied by their * coordinate
    
    for i in range(target_y-radius,radius+target_y+1):
        for j in range(target_x-radius,radius+target_x+1):
            pixelmultiplied_x=pixelmultiplied_x+image_data[i,j]*j
            pixelsum=pixelsum+image_data[i,j]
            pixelmultiplied_y=pixelmultiplied_y+image_data[i,j]*i
            pixel_count=pixel_count+1
    centroid_x=pixelmultiplied_x/pixelsum
    centroid_y=pixelmultiplied_y/pixelsum
    sumterm_x=0
    sumterm_y=0
    # sumterm_* is the square of sum of deviation of the count of pixel from the centroid divided by the total counts
    for x in range(target_y-radius,radius+target_y+1):
        for y in range(target_x-radius,radius+target_x+1):
            sumterm_x=sumterm_x+((square((y-centroid_x)/pixelsum))*image_data[x,y])
            sumterm_y=sumterm_y+((square((x-centroid_y)/pixelsum))*image_data[x,y])
    uncert_x=sqrt(sumterm_x)
    uncert_y=sqrt(sumterm_y)
    image_file.close()
    return centroid_x, centroid_y, uncert_x, uncert_y,pixelsum, pixel_count # <- replace with x centroid, y centroid, uncertainty in x, uncertainty in y

def findRadius(fits_file,target_x,target_y,radius):
    image_file=open(fits_file)
    image_data=np.array(fits.getdata(fits_file))
    pixelsum=0
    pixel_count=0
    for i in range(target_y-radius,radius+target_y+1):
        for j in range(target_x-radius,radius+target_x+1):
            pixelsum=pixelsum+image_data[i,j]
            pixel_count=pixel_count+1
    pixel_avg=pixelsum/pixel_count
    pixel_dev=0
    for i in range(target_y-radius,radius+target_y+1):
        for j in range(target_x-radius,radius+target_x+1):
            pixel_dev=pixel_dev+(pixel_count*square(image_data[i,j])/pixel_count)
    pixel_standard_deviation=pixel_dev-square(pixel_avg)
    pixel_standard_deviation=sqrt(pixel_standard_deviation)
    return pixel_standard_deviation

def time_independent_orbital_elements():
    import numpy as np
    from numpy import sqrt,square
    import math
    from math import radians,sin,cos,atan,pi,degrees
    import odlib
    from odlib import test_case ,w, omega, get_datafrom_file,inc,a, ecc,calculate_h,convert_togaussian_time,fill_arrays,findQuadrant,findrequired_observation
    data_lines,N=get_datafrom_file("Abbasi_input.txt")
    # initialize position,angular momentum and velocity vectors
    r=np.empty((int(N/4),3),float) 
    # position=r
    v=np.empty((int(N/4),3),float)
    h=np.empty((int(N/4),3),float)
    r=fill_arrays(data_lines,r,N,2)
    v=fill_arrays(data_lines,v,N,3)
    v=convert_togaussian_time(v,int(N/4),3)
    obs_number=findrequired_observation(data_lines)
    h=calculate_h(h,r,v,N,obs_number,False)
    h_mag=sqrt(square(h[0])+square(h[1])+square(h[2]))
    r_mag=sqrt(square(r[obs_number-1,0])+square(r[obs_number-1,1])+square(r[obs_number-1,2]))
    v_mag_square=(square(v[obs_number-1,0])+square(v[obs_number-1,1])+square(v[obs_number-1,2]))
    # 1
    a=a(r_mag,v_mag_square)
    # 2
    ecc=ecc(h_mag,a)
    # 3
    inc=inc(h)
    # 4
    omega=omega(h,h_mag,inc)
    # 5
    w,true_anomaly=w(obs_number,r,v,r_mag,omega,inc,a,ecc,h_mag)
    # convert to degrees
    omega=degrees(omega)
    w=degrees(w)
    inc=degrees(inc)
    return a,ecc,inc,omega,w,true_anomaly

def sky_background(fits_file,centroid_x,centroid_y,radius_in,radius_out):
    image_file=open(fits_file)
    image_data=np.array(fits.getdata(fits_file))
    sky_background=0
    pixel_count=0
    for i in range(int(centroid_y-radius_out),int(centroid_y+radius_out+1)):
        for j in range(int(centroid_x-radius_out),int(centroid_x+radius_out+1)):
            if sqrt(square(centroid_y-i)+square(centroid_x-j))<=radius_out and sqrt(square(centroid_y-i)+square(centroid_x-j))>=radius_in:
                sky_background=sky_background+image_data[i,j]
                pixel_count=pixel_count+1
    return sky_background/pixel_count,pixel_count

def newton_raphson(M,ecc,converg_par):
    Eguess = M
    from math import sin,cos,pi
    E_values = [Eguess]
    f = M -(Eguess- (ecc*sin(Eguess)))
    f_der = (ecc*cos(Eguess)) - 1
    E = Eguess-(f/f_der)
    E_values.append(E)
    i = 0
    while abs(E_values[i+1]-E_values[i]) > converg_par:
        Eguess = E
        f = M -(Eguess- (ecc*sin(Eguess)))
        f_der = (ecc*cos(Eguess)) - 1
        i += 1
        E = Eguess - (f/f_der)
        E_values.append(E) 
    return E

def mean_anomaly(r, v, h, r_mag, v_mag, h_mag, julian_date, a, ecc, k, true_anomaly):
    import numpy as np
    from numpy import square
    from math import sqrt,acos,pi,sin,degrees
    from odlib import findJulianTime,time_independent_orbital_elements,get_datafrom_file,fill_arrays,findrequired_observation,convert_togaussian_time,calculate_h

    cos_eccentric_anomaly = (1/ecc)*(1-r_mag/a)
    eccentric_anomaly = acos(cos_eccentric_anomaly)

    if true_anomaly>=pi and true_anomaly<=2*pi:
        eccentric_anomaly=(2*pi)-eccentric_anomaly

    mean_anomaly = eccentric_anomaly-(ecc*sin(eccentric_anomaly))

    T=float(julian_date)-(mean_anomaly*((a)**1.5)/k)

    return mean_anomaly,T, eccentric_anomaly

def convertangle_todegrees(angle,inhours):
        angle=angle.split(":")
        hours=int(angle[0])
        minutes=int(angle[1])
        seconds=float(angle[2])
        minutes=math.copysign(minutes,hours)
        seconds=math.copysign(seconds,hours)
        angleindegrees=hours+(minutes/60)+(seconds/3600)
        if inhours==True:
        # for RA, convert from hours to degrees
            angleindegrees=angleindegrees*15
        return(angleindegrees)

def convertangle_tohours(angle):
    angle=angle/15
    hours=int(angle)
    minutes=int((angle-hours)*60)
    seconds=(angle-hours-(minutes/60))*3600
    print(hours,":",minutes,":",seconds)

def convertangle_tosexagesimaldegrees(angle):
    hours=int(angle)
    minutes=int((angle-hours)*60)
    seconds=(angle-hours-(minutes/60))*3600
    print(hours,":",minutes,":",seconds)

def newton_raphson_general(start_val, converg_par, a, r2, r2dot, r2_mag, r2dot_mag, n, tau):
    def f_for_mog(x):
        f = x - (1-(r2_mag/a))*sin(x) + (dot(r2,r2dot))/(n*(a**2))*(1-cos(x)) - n*tau
        return f

    def f_der_for_mog(x):
        f_der = 1 - (1-(r2_mag/a))*cos(x) + ((dot(r2,r2dot))/(n*(a**2))*sin(x))
        return f_der

    x_guess = start_val
    x_values = [x_guess]

    f = f_for_mog(x_guess)
    f_der = f_der_for_mog(x_guess)

    x = x_guess-(f/f_der)
    x_values.append(x)
    i = 1

    while abs(x_values[i-1]-x_values[i]) > converg_par:
        x_guess = x
        f = f_for_mog(x_guess)
        f_der = f_der_for_mog(x_guess)
        i += 1
        x = x_guess-(f/f_der)
        x_values.append(x)
    
    return x

def finding_delta_E(ecc, n, tau, r2, r2dot, a):
    r2_mag = np.linalg.norm(r2)
    r2dot_mag = np.linalg.norm(r2dot)
    if ecc<=0.1:
        x_guess = n*tau
    else:
        signterm = (dot(r2,r2dot))/(n*a**2)*cos((n*tau) - (dot(r2,r2dot)/(n*a**2))) + (1-r2_mag/a)*sin((n*tau) - (dot(r2,r2dot)/(n*a**2)))
        sign = 1
        math.copysign(sign , signterm)
        x_guess = (n*tau) + (sign*0.85*ecc) - (dot(r2,r2dot))/(n*a**2)
    x = newton_raphson_general(x_guess, 1e-15, a, r2, r2dot, r2_mag, r2dot_mag, n, tau)
    return x

def SEL(taus,Sun2,rhohat2,Ds):
    import numpy as np
    from numpy import square,sqrt
    roots = np.array([0., 0., 0.]) #for up to three real, positive roots
    rhos = np.array([0., 0., 0.]) #range values for each real, positive root
    tau1 = taus[0]
    tau3 = taus[1]
    tau = taus[2]
    D0 = Ds[0]
    D21 = Ds[1]
    D22 = Ds[2]
    D23 = Ds[3]
    A1 = tau3/tau
    A3 = -tau1/tau
    B1 = (A1/6)*((tau**2)-(tau3**2))
    B3 = (A3/6)*((tau**2)-(tau1**2))
    A = ((A1*D21)-D22+(A3*D23))/-D0
    B = ((B1*D21)+(B3*D23))/-D0
    E = -2*(np.dot(rhohat2,Sun2))
    F = dot(Sun2, Sun2)
    a = -(square(A)+(A*E)+F)
    b = -((2*A*B)+(B*E))
    c = -square(B)
    all_roots = np.polynomial.polynomial.polyroots(np.array([c,0,0,b,0,0,a,0,1]))
    all_roots = np.real(all_roots)
    n = 0
    
    for i in range(len(all_roots)):
        if all_roots[i]>=0:
            roots[n] = all_roots[i]
            n += 1
  
    for i in range(0,3):
        rhos[i]=A+B/(roots[i]**3)

    return(roots,rhos)

def fg_first(tau,r2_mag):
    mu = 1.00000000
    u = mu/(r2_mag)**3
 
    # second order
    f = 1 - ((u/2)*tau**2) 
    g = tau - u/6*tau**3 
    return f, g

def fg_fourthorder(tau,r2,r2dot):
    r2_mag = np.linalg.norm(r2)
    r2dot_mag = np.linalg.norm(r2dot)
    mu = 1.00000000
    u = mu/(np.linalg.norm(r2))**3
    z = (np.dot(r2,r2dot))/(np.linalg.norm(r2))**2
    q = np.dot(r2dot,r2dot)/(np.linalg.norm(r2))**2 - u 

    # fourth order
    f = 1 - ((u/2)*tau**2) + (u*z*0.5*tau**3) + 1/24*((3*u*q)-(15*u*z**2)+u**2)*tau**4
    g = tau - u/6*tau**3 + 0.25*u*z*tau**4

    return f, g 

def fg_thirdorder(tau,r2,r2dot):
    r2_mag = np.linalg.norm(r2)
    r2dot_mag = np.linalg.norm(r2dot)
    mu = 1.0000 
    
    u = mu/(np.linalg.norm(r2))**3
    z = (np.dot(r2,r2dot))/(np.linalg.norm(r2))**2

    # third order
    f = 1 - ((u/2)*tau**2) + (u*z*0.5*tau**3)
    g = tau - u/6*tau**3 

    return(f,g) 

def fg_functions(tau,r2,r2dot):
    import odlib
    r2_mag = np.linalg.norm(r2)
    r2dot_mag = np.linalg.norm(r2dot)
    h_mag = np.linalg.norm(np.cross(r2,r2dot))
    a = odlib.a(r2_mag,r2dot_mag**2)
    ecc = odlib.ecc(h_mag,a)
    mu = 1.00000000
    n = sqrt(1/a**3)
    
    delta_E = finding_delta_E(ecc, n, tau, r2, r2dot, a)

    # functions
    f = 1 - (a/r2_mag)*(1-cos(delta_E))
    g = tau + 1/n*(sin(delta_E)-delta_E)

    return(f,g) 

def percent_error(actual, calculated):
    percent_error = abs((calculated - actual))/actual * 100
    return percent_error

def st_dev (N, mean, data):
    sum_sd = 0
    for i in range(N):
        sum_sd = sum_sd + square(data[i] - mean)
    sd = sqrt(1/(N-1)*sum_sd)
    return sd

def sdom(sd,N):
    sdom=sd/sqrt(N)  
    return sdom

def ephemeris_generator(a,ecc,inc,omega,w,t,Tp,T,MA,earth_sun):
    from math import sin, cos, asin, acos, sqrt
    k = 0.017202098947
    n = k / sqrt(a**3) 
    obl = radians(23.4366)
    M = n*(t-T)+MA
    Tp = t - (M*(a**1.5))/k
    E = newton_raphson(M,ecc,1e-12)
    r=np.array([[a*cos(E)-a*ecc],
            [a*sqrt(1-(ecc**2))*sin(E)],
            [0]])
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
    rho = np.empty((3,1),float)
    for i in range(3):
        rho[i] = np.array(r_eq[i] + earth_sun[i])
 
    rhohat=np.empty((3,1),float)
    for i in range(3):
        rhohat[i] = np.array(rho[i]/np.linalg.norm(rho))
 
    dec = asin(rhohat[2])
    cos_ra = rhohat[0]/cos(dec)
    sin_ra = rhohat[1]/cos(dec)
    ra = findQuadrant(sin_ra,cos_ra)

    return ra,dec
    
def ra_from_r (r2, rdot2, earth_sun, second_obs, julian_date):
    import numpy as np
    import odlib as od

    k = 0.017202098947

    r_mag = np.linalg.norm(r2)
    rdot_mag = np.linalg.norm(rdot2)

    h = np.cross(r2, rdot2)
    h_mag = np.linalg.norm(h)

    # 1
    a = od.a(r_mag, rdot_mag**2)
    # 2
    ecc = od.ecc(h_mag, a)
    # 3
    inc = od.inc(h)
    # 4
    omega = od.omega(h,h_mag,inc)
    # 5
    w, true_anomaly = od.w(r2, rdot2, r_mag, omega, inc, a, ecc, h_mag)
    # 6
    M, Tp, beta = od.mean_anomaly(r2, rdot2, h, r_mag, rdot_mag, h_mag, second_obs, a, ecc, k, true_anomaly)

    n = k/(a**3)**2
    ra, dec = ephemeris_generator(a, ecc, inc, omega, w, julian_date, Tp, second_obs, M, earth_sun)
    return ra

def dec_from_r (r2, rdot2, earth_sun, second_obs, julian_date):
    import numpy as np
    import odlib as od

    k = 0.017202098947

    
    r_mag = np.linalg.norm(r2)
    rdot_mag = np.linalg.norm(rdot2)

    h = np.cross(r2, rdot2)
    h_mag = np.linalg.norm(h)

    # 1
    a = od.a(r_mag, rdot_mag**2)
    # 2
    ecc = od.ecc(h_mag, a)
    # 3
    inc = od.inc(h)
    # 4
    omega = od.omega(h,h_mag,inc)
    # 5
    w, true_anomaly = od.w(r2, rdot2, r_mag, omega, inc, a, ecc, h_mag)
    # 6
    M, Tp, beta = od.mean_anomaly(r2, rdot2, h, r_mag, rdot_mag, h_mag, second_obs, a, ecc, k, true_anomaly)

    n = k/(a**3)**2
    ra,dec = ephemeris_generator(a, ecc, inc, omega, w, julian_date, Tp, second_obs, M, earth_sun)
    return dec

def orbital_elements (r, rdot, julian_date):
    import numpy as np
    import odlib as od

    k = 0.017202098947

    r_mag = np.linalg.norm(r)
    rdot_mag = np.linalg.norm(rdot)

    h = np.cross(r, rdot)
    h_mag = np.linalg.norm(h)

    # 1
    a = od.a(r_mag, rdot_mag**2)
    # 2
    ecc = od.ecc(h_mag, a)
    # 3
    inc = od.inc(h)
    # 4
    omega = od.omega(h,h_mag,inc)
    # 5
    w, true_anomaly = od.w(r, rdot, r_mag, omega, inc, a, ecc, h_mag)
    print("ddd",w, true_anomaly)
    # 6
    M, alpha, beta = od.mean_anomaly(r, rdot, h, r_mag, rdot_mag, h_mag, julian_date, a, ecc, k, true_anomaly)

    return a, ecc, inc, omega, w, M

