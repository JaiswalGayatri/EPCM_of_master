from collections import Counter
import numpy as np
from math import *
import unittest

class Test(unittest.TestCase):

    def test_(self):
        xCells = 1
        yCells = 15
        zCells = 45
        deltaT = 0.0002
        tMax = 0.02
        deltaX = 0.015
        deltaY = 0.01
        deltaZ = 0.01
        cellVol = deltaX*deltaY*deltaZ
        partVol = pi/6*(2500e-6)**3
        nPart = 24750

        times = [t for t in np.arange(0,0.01,deltaT)]
        totalParticleVolume = nPart*partVol
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            
            ## Void fraction calculated by MPC solver
            calcAlpha = np.loadtxt(str(tFolder)+'/alpha.air',skiprows=22,dtype=str)[:zCells*yCells*xCells]
            particleVolume = np.array([cellVol*(1-float(x)) for x in calcAlpha])
            totalParticleVolumeCalc = sum(particleVolume)

            ## Test difference
            diff = totalParticleVolumeCalc - totalParticleVolume
            
            # The error should be less than 2% of a single particle volume
            self.assertTrue(diff/partVol<0.02,'Particle numbers are not conserved!')

if __name__ == '__main__':
    unittest.main()
