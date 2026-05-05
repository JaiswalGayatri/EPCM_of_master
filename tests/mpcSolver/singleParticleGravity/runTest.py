import matplotlib.pyplot as plt
import numpy as np
import unittest

class Test(unittest.TestCase):
    def test_(self):

        deltaT = 0.01
        tMax = 0.2

        # get free-fall predicted z-coordinate
        predictedData = np.loadtxt('predictedHeight',skiprows=1,dtype=float)[:-1]

        # get simulation z-coordinate
        simulationData = []
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            simulationData.append([t, np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[2]])

        # test predicted path versus calculated path
        diff = predictedData - np.array(simulationData)
        #print diff
        self.assertTrue(all(diff.flatten()==0))

        # plot predicted trajectory versus simulated trajectory
        #plt.figure()
        #plt.plot(predictedData[:,0],predictedData[:,1],'r-',label='Predicted data')
        #plt.plot(np.array(simulationData)[:,0],np.array(simulationData)[:,1],'b*',label='Simulated data')

        #plt.xlabel('t (s)')
        #plt.ylabel('z (m)')

        #plt.legend()
        #plt.savefig('ParticleTrajectory.pdf',bbox_inches='tight')

        #plt.show()
if __name__ == '__main__':
    unittest.main()
