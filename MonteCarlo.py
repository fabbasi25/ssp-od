import numpy
import math
from numpy import square, sqrt 
dot=[]
sum = 0
N = 300
for n in range(N):
    dots_in_pi = 0
    for i in range(10000):
        dot_x = 2*(numpy.random.random())
        dot_y = 2*(numpy.random.random())
        if sqrt(square(dot_x-1)+square(dot_y-1))<=1.:
            dots_in_pi = dots_in_pi + 1
    sum = dots_in_pi + sum
    dot.append(4*dots_in_pi/10000)
pi = 4 * sum/(10000*N)
sum_sd = 0
for x in range(0,50):
    sum_sd = sum_sd + square(float(dot[x])-pi)
sd = sqrt(1/(N-1)*sum_sd)
sdom=sd/sqrt(N)
percent_error = abs(pi-math.pi)*100/math.pi

print("**************************")
print("Calculated pi = ",pi)
print("Expected pi = ", math.pi)
print("Percent error",percent_error)
print("Standard Deviation",sd)
print("SDOM",sdom)
print("***************************")

