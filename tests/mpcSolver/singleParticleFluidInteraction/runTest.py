import matplotlib.pyplot as plt
import numpy as np
import unittest
from math import *
from numpy import linalg as LA

numXCells = 15
numYCells = 15
numZCells = 15
deltaX = 0.01
deltaY = 0.01
deltaZ = 0.01

fluidCellMass = 0.01*0.01*0.01*1.2
particleMass = pi/6*3000e-6**3*2505

deltaT = 0.01
tMax = 0.8


def getVelocities(file):
    raw = np.loadtxt(file,skiprows=22,delimiter="()",dtype=str)[:numXCells*numYCells*numZCells]
    velocities = []
    for line in raw:
        velocities.append(line.replace(')','').replace('(','').split())
    return np.array(velocities).astype(float)


class Test(unittest.TestCase):
    def test_(self):

        # get particle and fluid momenta
        particleMomentum = []
        fluidMomentum = []
        fluidMomentum.append([0,0,0])
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            particleMomentum.append(np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)*particleMass)
            if t>0:
                fluidVelocities = getVelocities(str(tFolder)+'/U.air')
                fluidMomentum.append(np.sum(fluidVelocities,axis=0)*fluidCellMass)
       
        diffMomentum = [particleMomentum[0] - (x + y) for (x,y) in zip(particleMomentum,fluidMomentum)]
        
        # test predicted velocity versus calculated velocity
        self.assertTrue(all(LA.norm(diffMomentum,axis=1)<0.02*LA.norm(particleMomentum[0])),'Momentum difference between particle and fluid too large!')

        # plot fluid and particle momenta, plus difference
        #plt.figure()
        #plt.plot(times,LA.norm(particleMomentum,axis=1),'r+',label='Particle momentum')
        #plt.plot(times,LA.norm(fluidMomentum,axis=1),'b+',label='Fluid momentum')
        #plt.plot(times,LA.norm(diffMomentum,axis=1),'g-',label='Difference')

        #plt.xlabel('t (s)')
        #plt.ylabel('|p| (kgm/s)')
        #plt.legend()
        #plt.savefig('ParticleFluidMomentumExchange.pdf',bbox_inches='tight')

        #plt.figure(2)
        #plt.plot(times,LA.norm(diffMomentum,axis=1)/LA.norm(particleMomentum[0]),'r-',label='Relative error')
        
        #plt.xlabel('t (s)')
        #plt.ylabel('(p_p(0) - p_p(t) + p_f(t))/p_p(0)')
        #plt.legend()
        #plt.savefig('RelativeErrorParticleFluidMomentumExchange.pdf',bbox_inches='tight')

        #plt.show()

if __name__ == '__main__':
    unittest.main()
