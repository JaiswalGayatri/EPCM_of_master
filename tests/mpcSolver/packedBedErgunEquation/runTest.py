import matplotlib.pyplot as plt
import numpy as np
import unittest
from math import *
from numpy import linalg as LA

numXCells = 15
numYCells = 15
numZCells = 60
deltaX = 0.01
deltaY = 0.01
deltaZ = 0.0025

tMax = 0.1
partD = 6000e-6
mu = 1.8816e-5
rhof = 1.2

alpha = 0.547611 #by construction of the test

def getVelocities(file):
    raw = np.loadtxt(file,skiprows=22,delimiter="()",dtype=str)[:numXCells*numYCells*numZCells]
    rawFiltered = [float(line.replace(')','').replace('(','').split()[2]) for line in raw]
    velocities = []
    for z in xrange(numZCells):
        velocities.append(sum(rawFiltered[z*numXCells*numYCells:(z+1)*numXCells*numYCells])/(numXCells*numYCells))
    return np.array(velocities)

def getPressure(file):
    raw = np.loadtxt(file,skiprows=22,delimiter="()",dtype=str)[:numXCells*numYCells*numZCells]
    rawFiltered = [float(line) for line in raw]
    pressure = []
    for z in xrange(numZCells):
        pressure.append(sum(rawFiltered[z*numXCells*numYCells:(z+1)*numXCells*numYCells])/(numXCells*numYCells))
    return np.array(pressure)


class Test(unittest.TestCase):
    def test_(self):

        # get fluid velocity and pressure aggregated over the x and y component
        fluidVelocity = getVelocities(str(tMax)+'/U.air')
        fluidPressure = getPressure(str(tMax)+'/p')
      
        # calculate the predicted pressure drop and compare with the measured pressure drop
        # pressure and velocity not stable close to the beginning and end of the bed 
        # hence the range of 5 < column < 36
        calcPressureDrop = []
        predPressureDrop = []
        for column in xrange(5,36):
            calcPressureDrop.append((fluidPressure[column] - fluidPressure[column-1])*rhof/deltaZ)
            uSf = (fluidVelocity[column] + fluidVelocity[column-1])/2*alpha
            # Ergun pressure drop equation
            predPressureDrop.append(-(150*(1-alpha)**2/alpha**3*mu/partD**2*uSf+1.75/partD*(1-alpha)/alpha**3*rhof*uSf**2))
        self.assertTrue(all(abs(np.array(predPressureDrop)-np.array(calcPressureDrop))/abs(np.array(predPressureDrop))<0.01),'Predicted and simulated pressure drop are too different!')
        
        # plot predicted and calculated pressure drop
        #plt.figure()
        #plt.plot([(z)*deltaZ for z in range(5,36,1)],predPressureDrop,'r-',label='Ergun pressure drop')
        #plt.plot([(z)*deltaZ for z in range(5,36,1)],calcPressureDrop,'b*',label='Simulated pressure drop')

        #plt.xlim([0,.09])
        #plt.xlabel('z (m)')
        #plt.ylabel('PL/rho (m/s^2)')
        #plt.legend()
        #plt.savefig('PackedBedPressureDrop.pdf',bbox_inches='tight')

        #plt.show()

if __name__ == '__main__':
    unittest.main()
