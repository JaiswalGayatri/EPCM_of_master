import matplotlib.pyplot as plt
import numpy as np
import unittest
from math import *
from numpy import linalg as LA

numXCells = 1
numYCells = 1
numZCells = 15
deltaX = 0.15
deltaY = 0.15
deltaZ = 0.01

particleVolume = pi/6*3000e-6**3
particleMass = particleVolume*2505
fluidDensity = 1.2

deltaT = 0.01
tMax = 0.1


def getPressureGradient(file):
    raw = np.loadtxt(file,skiprows=22,delimiter="()",dtype=str)[:numXCells*numYCells*numZCells]
    gradP = []
    for line in raw:
        gradP.append(line.replace(')','').replace('(','').split()[2])
    return np.array(gradP).astype(float)


class Test(unittest.TestCase):
    def test_(self):

        # get particle acceleration and pressure gradient of fluid
        # as well as particle position (for correct pressure gradient)
        particleAcc = []
        particlePosition = []
        pressureGradient = [0]
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            particleAcc.append(np.loadtxt('lagrangian/'+str(tFolder)+'/particleForces',dtype=float)[2]/particleMass)
            particlePosition.append(np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[2])            
            if t>0:
                pressureGrad = getPressureGradient(str(tFolder)+'/gradP')
                pressureGradient.append(pressureGrad[floor(particlePosition[-1]/deltaZ)])
      
        # acceleration is lagging, i.e. a force is only experienced at t=2*deltaT,
        # since pressure field is 0 at t=0, which is used for particle update at t=1*deltaT
        predictedAcc = [0]
        predictedAcc+=[-particleVolume*pressureGradient[x-1]*fluidDensity/particleMass for x in range(1,len(times)) ]
        
        # test predicted velocity versus calculated velocity
        # zero acceleration for first two time steps
        diff = (np.array(predictedAcc[2:])-np.array(particleAcc[2:]))/np.array(predictedAcc[2:])
        self.assertTrue(all(diff<1e-5))

        # plot fluid and particle momenta, plus difference
        #plt.figure()
        #plt.plot(times[2:],predictedAcc[2:],'r*',label='Calculated particle acceleration')
        #plt.plot(times[2:],particleAcc[2:],'b-',label='Simulated particle acceleration')

        #plt.xlabel('t (s)')
        #plt.ylabel('a (m/s^2)')
        #plt.legend()
        #plt.savefig('PressureGradientAcceleration.pdf',bbox_inches='tight')

        #plt.show()

if __name__ == '__main__':
    unittest.main()
