partPos = open('constant/particlePositions', 'w')
partVel = open('constant/particleVelocities', 'w')
pos = [0.01*x+0.5*0.01 for x in xrange(0,15)]
deltaZ = 0.1/40

for x in xrange(0,15):
    for y in xrange(0,15):
        for z in xrange(0,40):
            partPos.write(str(pos[x])+' '+str(pos[y])+' '+str((z+0.5)*deltaZ)+'\n')
            partVel.write('0 0 0\n')

partPos.close()
partVel.close()
