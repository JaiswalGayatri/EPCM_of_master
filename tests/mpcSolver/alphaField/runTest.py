from collections import Counter
import numpy as np
from math import *
import unittest

class Test(unittest.TestCase):

    def test_(self):
        deltaT = 0.01
        tMax = 0.04
        zCells = 60
        deltaX = 0.18
        deltaY = 0.18
        deltaZ = 0.72/zCells
        cellVol = deltaX*deltaY*deltaZ
        partVol = pi/6*(3000e-6)**3

        alphaMin = 0.1

        simulationData = []
        times = [t for t in np.arange(0,0.01,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            
            ## Calculated void fraction based on particle positions
            z_positions = np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[:,2]  
            z_cellIndex = [int(position/deltaZ) for position in z_positions]
            z_countPerCell = [z_cellIndex.count(x) for x in range(0,zCells)]
            z_alphaPerCell = [max(alphaMin,(1 - z_countPerCell[x]*partVol/cellVol)) for x in range(0,zCells)]

            ## Void fraction calculated by MPC solver
            calcAlpha = np.loadtxt(str(tFolder)+'/alpha.air',skiprows=22,dtype=str)[:zCells]
            calcAlpha = np.array([float(x) for x in calcAlpha])
            
            ## Test difference
            diff = z_alphaPerCell - calcAlpha
            #print diff
            self.assertTrue(all(diff<1e-4))

if __name__ == '__main__':
    unittest.main()
