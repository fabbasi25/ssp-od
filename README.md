**SSP 2020 Orbit Determination Code** <br>
This contains my code to compute the six orbital elements of a near-Earth 2011JT9 from three optical observations.

**OD_FINAL.pdf:** is a pdf report about the entire research project, written by Helen Zhao, Wilson Zhang, FNA, which outlines observation methods, data analysis techniques, and the results obtained.  <br>
**Abbasi_OD.py:** runs the full orbit determination pipeline and returns orbital elements of the asteroid.  <br>
**OD4.py:** is an ephemeris generator, which uses the orbital elements to compute the celestial coordinates (RA and declination) of the asteroid. <br>
**Monte_Carlo_OD.py:** runs Monte Carlo simulations for the orbit determination code and returns averaged values of orbital elements with errors.  <br>
**Monte_Carlo.py:** (unrelated) estimates value of pi by running Monte Carlo simulations to find the area of circle inscribed in a unit square.  <br>
**odlib.py:** is a function library containing e.g. calculating orbital elements, Newton's method, unit conversions, etc.  

**2011JT9.txt:** is the input file for OD4, Abbasi_OD, and Monte_Carlo_OD  <br>
**Abbasi_OD4_input.txt:** is the input file for OD4.  <br>
