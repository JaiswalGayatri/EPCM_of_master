import matplotlib.pyplot as plt
import numpy as np

velRe053 = np.loadtxt('VelTrajectoryReyn053',skiprows=1,dtype=float)
velRe42 = np.loadtxt('VelTrajectoryReyn42',skiprows=1,dtype=float)
velRe3183 = np.loadtxt('VelTrajectoryReyn3183',skiprows=1,dtype=float)
simRe053 = np.loadtxt('SimTrajReyn053',skiprows=1,dtype=float)
simRe42 = np.loadtxt('SimTrajReyn42',skiprows=1,dtype=float)
simRe3183 = np.loadtxt('SimTrajReyn3183',skiprows=1,dtype=float)

plt.figure()
plt.plot(velRe053[:,0],velRe053[:,1],'r-',label='Numerical Solution, Re=0.53')
plt.plot(velRe42[:,0],velRe42[:,1],'b-',label='Numerical Solution, Re=42')
plt.plot(velRe3183[:,0],velRe3183[:,1],'g-',label='Numerical Solution, Re=3183')
plt.plot(simRe053[:,0],simRe053[:,1],'r*',label='Simulated Solution, Re=0.53')
plt.plot(simRe42[:,0],simRe42[:,1],'b*',label='Simulated Solution, Re=42')
plt.plot(simRe3183[:,0],simRe3183[:,1],'g*',label='Simulated Solution, Re=3183')

plt.xlabel('t (s)')
plt.ylabel('v_z (m/s)')

plt.legend()
plt.savefig('CombinedVelProfiles.pdf',bbox_inches='tight')

plt.show()
