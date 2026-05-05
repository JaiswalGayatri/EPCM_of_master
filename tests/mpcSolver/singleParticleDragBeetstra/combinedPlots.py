import matplotlib.pyplot as plt
import numpy as np

velRe055 = np.loadtxt('VelTrajectoryReyn055',skiprows=1,dtype=float)
velRe41 = np.loadtxt('VelTrajectoryReyn41',skiprows=1,dtype=float)
velRe2129 = np.loadtxt('VelTrajectoryReyn2129',skiprows=1,dtype=float)
simRe055 = np.loadtxt('SimTrajReyn055',skiprows=1,dtype=float)
simRe41 = np.loadtxt('SimTrajReyn41',skiprows=1,dtype=float)
simRe2129 = np.loadtxt('SimTrajReyn2129',skiprows=1,dtype=float)

plt.figure()
plt.plot(velRe055[:,0],velRe055[:,1],'r-',label='Numerical Solution, Re=0.55')
plt.plot(velRe41[:,0],velRe41[:,1],'b-',label='Numerical Solution, Re=41')
plt.plot(velRe2129[:,0],velRe2129[:,1],'g-',label='Numerical Solution, Re=2129')
plt.plot(simRe055[:,0],simRe055[:,1],'r*',label='Simulated Solution, Re=0.55')
plt.plot(simRe41[:,0],simRe41[:,1],'b*',label='Simulated Solution, Re=41')
plt.plot(simRe2129[:,0],simRe2129[:,1],'g*',label='Simulated Solution, Re=2129')

plt.xlabel('t (s)')
plt.ylabel('v_z (m/s)')

plt.legend()
plt.savefig('CombinedVelProfiles.pdf',bbox_inches='tight')

plt.show()
