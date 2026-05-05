import matplotlib.pyplot as plt
import numpy as np
import unittest

class Test(unittest.TestCase):
    def test_(self):

        deltaT = 0.1
        tMax = 4

        # get predicted terminal z-velocity
        predictedTermVel = np.loadtxt('VelTrajectory',skiprows=1,dtype=float)

        # get simulation z-coordinate
        simulationData = []
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            simulationData.append([t, np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)[2]])

        # test predicted velocity versus calculated velocity
        diff = predictedTermVel[:,1][:len(np.array(simulationData))] - np.array(simulationData)[:,1]
        #print simulationData
        #print diff
        self.assertTrue(all(diff<1e-2))

        # plot predicted trajectory versus simulated trajectory
        #plt.figure()
        #plt.plot(np.array(predictedTermVel)[:,0],predictedTermVel[:,1],'r-',label='Predicted velocity')
        #plt.plot(np.array(simulationData)[:,0],np.array(simulationData)[:,1],'b*',label='Simulated data')

        #plt.xlabel('t (s)')
        #plt.ylabel('v_z (m/s)')

        #plt.legend()
        #plt.savefig('ParticleVelocityBeetstra.pdf',bbox_inches='tight')

        #plt.show()

        #np.savetxt('SimTrajReyn2129',simulationData);
if __name__ == '__main__':
    unittest.main()
