import matplotlib.pyplot as plt
import numpy as np
import unittest

class Test(unittest.TestCase):
    def test_(self):
        print 'Testing verticle bounce (normal direction only)'
        deltaT = 0.1
        tMax = 10

        # get predicted terminal z-velocity
        predictedVertBounce = np.loadtxt('bouncingVertParticle',skiprows=1,dtype=float)

        # get simulation z-coordinate
        posData, velData = [], []
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            posData.append([t, np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[:,2][0]])            
            velData.append([t, np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)[:,2][0]])

        # test predicted velocity versus calculated velocity
        posDiff = predictedVertBounce[:,1][:-1] - np.array(posData)[::10,1]
        velDiff = predictedVertBounce[:,2][:-1] - np.array(velData)[::10,1]
        #print posDiff, velDiff
        self.assertTrue(all(posDiff<1e-6),'Position arrays not matching')
        self.assertTrue(all(velDiff<1e-6),'Velocity arrays not matching')
        
        # plot predicted trajectory versus simulated trajectory
        #plt.figure()
        #plt.plot(np.array(posData)[:,0],np.array(posData)[:,1],'b.',label='Predicted position')
        #plt.plot(np.array(predictedVertBounce)[:,0],predictedVertBounce[:,1],'r*',label='Predicted position',markersize=10)

        #plt.xlabel('t (s)')
        #plt.ylabel('z (m)')

        #plt.legend()
        #plt.savefig('ParticleVertBounce.pdf',bbox_inches='tight')

        #plt.show()

    def test_2(self):
        print '\nTesting box bounce (normal + tangential direction, both sticking and sliding contact)'
        deltaT = 0.1
        tMax = 10

        # get predicted terminal z-velocity
        # predictedVertBounce = np.loadtxt('bouncingVertParticle',skiprows=1,dtype=float)

        # get simulation z-coordinate
        posDataSliding, velDataSliding = [], []
        posDataSticking, velDataSticking = [], []
        posDataDoubleBounce, velDataDoubleBounce = [], []
        times = [t for t in np.arange(0,tMax,deltaT)]
        for t in times:
            tFolder = int(round(t)) if abs(t-round(t))<1e-8 else t
            posDataSliding.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[1]])
            velDataSliding.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)[1]])
            posDataSticking.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[2]])
            velDataSticking.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)[2]])
            posDataDoubleBounce.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particlePositions',dtype=float)[3]])
            velDataDoubleBounce.append(
                    [t, np.loadtxt('lagrangian/'+str(tFolder)+'/particleVelocities',dtype=float)[3]])
                       
        # test predicted velocity and position versus calculated velocity
        posDataSlidingFiltx = [x[1][0] for x in posDataSliding]
        posDataSlidingFiltz = [x[1][2] for x in posDataSliding]
        posDataStickingFiltx = [x[1][0] for x in posDataSticking]
        posDataStickingFiltz = [x[1][2] for x in posDataSticking]
        posDataDoubleBounceFiltx = [x[1][0] for x in posDataDoubleBounce]
        posDataDoubleBounceFiltz = [x[1][2] for x in posDataDoubleBounce]
 
        velDataSlidingFiltx = [x[1][0] for x in velDataSliding]
        velDataSlidingFiltz = [x[1][2] for x in velDataSliding]
        velDataStickingFiltx = [x[1][0] for x in velDataSticking]
        velDataStickingFiltz = [x[1][2] for x in velDataSticking]
        velDataDoubleBounceFiltx = [x[1][0] for x in velDataDoubleBounce]
        velDataDoubleBounceFiltz = [x[1][2] for x in velDataDoubleBounce]
        
        self.assertEqual(posDataSlidingFiltx[1],0.168975)
        self.assertEqual(posDataSlidingFiltz[1],0.0052485)
        self.assertEqual(posDataStickingFiltx[1],0.151739)
        self.assertEqual(posDataStickingFiltz[1],0.0052485)
        self.assertEqual(posDataDoubleBounceFiltx[1],0.190554)
        self.assertEqual(posDataDoubleBounceFiltz[1],0.00454908)
        
        self.assertEqual(velDataSlidingFiltx[1],0.17015)
        self.assertEqual(velDataSlidingFiltz[1],0.1485)
        self.assertEqual(velDataStickingFiltx[1],0.0124)
        self.assertEqual(velDataStickingFiltz[1],0.1485)
        self.assertEqual(velDataDoubleBounceFiltx[1],-0.17607)
        self.assertEqual(velDataDoubleBounceFiltz[1],0.109098)
        
        #print 'Sliding particle, x & z position and velocity before wall contact' 
        #print posDataSlidingFiltx[0], posDataSlidingFiltz[0]
        #print velDataSlidingFiltx[0], velDataSlidingFiltz[0]
        
        #print 'Sliding particle, x & z position and velocity after wall contact' 
        #print posDataSlidingFiltx[1], posDataSlidingFiltz[1]
        #print velDataSlidingFiltx[1], velDataSlidingFiltz[1]

        #print 'Sticking particle, x & z position and velocity before wall contact' 
        #print posDataStickingFiltx[0], posDataStickingFiltz[0]
        #print velDataStickingFiltx[0], velDataStickingFiltz[0]
        
        #print 'Sticking particle, x & z position and velocity after wall contact' 
        #print posDataStickingFiltx[1], posDataStickingFiltz[1]
        #print velDataStickingFiltx[1], velDataStickingFiltz[1]

        #print 'DoubleBounce particle, x & z position and velocity before wall contact' 
        #print posDataDoubleBounceFiltx[0], posDataDoubleBounceFiltz[0]
        #print velDataDoubleBounceFiltx[0], velDataDoubleBounceFiltz[0]
        
        #print 'DoubleBounce particle, x & z position and velocity after wall contact' 
        #print posDataDoubleBounceFiltx[1], posDataDoubleBounceFiltz[1]
        #print velDataDoubleBounceFiltx[1], velDataDoubleBounceFiltz[1]



if __name__ == '__main__':
    unittest.main()
