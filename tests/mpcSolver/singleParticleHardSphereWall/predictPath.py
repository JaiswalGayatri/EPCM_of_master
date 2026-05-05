#h = 0.1
#v = -0.2
#en = 0.99

#print 0, h, v
# vertical bouncing particle without external forces, with zmin=0, zmax=0.2
#h_init = h
#v_init = v
#for t in range(0,10):
#    if v_init > 0:
#        t_before = (0.2-150e-6 - (h_init))/v_init
#    else:
#        t_before = (h_init-150e-6)/abs(v_init)
#    t_after = 1 - t_before
#    v_after = -en*v_init
#    if v_after > 0:
#        h_after = v_after*t_after+150e-6
#    else:
#        h_after = (0.2 + v_after*t_after)-150e-6
#    h_init = h_after
#    v_init = v_after
#    print t+1,h_after,v_after

x_before = 0.1
z_before = 0.1
ux_before = 0.2
uz_before = -0.15

xMin = 0
xMax = 0.2
zMin = 0
zMax = 0.2

for t in range(0,10):
    x_after = x_before + ux_before
    if x_after
