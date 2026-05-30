import sys
import math
import numpy as np
import numpy.ma as ma
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.ticker import MaxNLocator

from struct import *
from const import *
from ijpt  import *
from latpt import *
from grid  import *

#---------------------------------------------------------------
#Vessel Icing constants, cm/hr:
icing_a = 2.73E-02
icing_b = 2.91E-04
icing_c = 1.84E-06
#freezing point of sea water in algorithm
tf = -1.7

#working variables:
#mapper  = global_nmc_nthdeg(1) 
mapper  = global_nmc_nthdeg(4) 
nx = int(mapper.nx)
ny = int(mapper.ny)
dx = mapper.dlon
dy = mapper.dlat
lons = np.mgrid[slice(dx/2, 360., dx)]
lats = np.mgrid[slice(90., -90.1, dy)]

ll = latpt
#icing_rate  = np.zeros((nx, ny))
icing_rate  = np.zeros((ny, nx))

#=========================================================
#read static sst, land, ice
fin = open('sst','rb')
binary = fin.read()
sst = to2d_beta(binary, ny, nx, 0)
fin.close()
#convert to C if needed
if (sst.max() > 150) :
   sst -= 273.15

#masks based on sst:
om3 = ma.masked_array(sst > 12.0)
om4 = ma.masked_array(sst < tf)
omask = ma.mask_or(om3, om4)

#From pcolormesh sample ------------------------------------------

#levels = MaxNLocator(nbins=15).tick_values(sst.min(), sst.max())
#levels = (-40, -10, -2, 0, 12, 20, 30, 50)
levels = (-70, tf, 0, 6, 12, 21, 35)
cmap = plt.get_cmap('PiYG')
norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
fig, ax0 = plt.subplots(nrows=1)

ax0.set(xlabel = "Longitude")
ax0.set(ylabel = "Latitude")
ax0.set_title('Surface temperature (K)')

sst2 = np.zeros((nx, ny))
#im = ax0.pcolormesh(lons, lats, sst, cmap=cmap, norm=norm, alpha = 99.0)
im = ax0.pcolormesh(lons, lats[0:int(ny/4)], sst[0:int(ny/4),:], cmap=cmap, norm=norm, alpha = 99.0)
fig.colorbar(im, ax=ax0)

plt.show()
plt.close()
#----------------------------------------
#exit()

flice = open('landice','rb')
binary = flice.read()
land = to2d_beta(binary, ny, nx, 0)
ice  = to2d_beta(binary, ny, nx, 1)
flice.close()

#Ice colormesh:
#levels = (0,0.15,0.50,0.875,0.95,1.0)
#norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
#fig, ax0 = plt.subplots(nrows=1)
#
#ax0.set_title('Ice concentration')
#ax0.set(xlabel = "Longitude")
#ax0.set(ylabel = "Latitude")
#im = ax0.pcolormesh(lons, lats, ice, cmap=cmap, norm=norm, alpha = 99.0)
#fig.colorbar(im, ax=ax0)
#plt.show()

#Land colormesh:
#levels = (0,0.25,0.5,0.75,1,1.5,2)
#norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
#fig, ax0 = plt.subplots(nrows=1)
#
#ax0.set_title('Land Mask')
#ax0.set(xlabel = "Longitude")
#ax0.set(ylabel = "Latitude")
#im = ax0.pcolormesh(lons, lats, land, cmap=cmap, norm=norm, alpha = 99.0)
#fig.colorbar(im, ax=ax0)
#plt.show()


#----------------------------------------------------
#OMask = true if it not possible to have icing:
#omask = ma.masked_array(land > 0.5 or ice > 0.5 or sst < tf or sst > 12.0)
om1 = ma.masked_array(land > 0.5)
om2 = ma.masked_array(ice > 0.5)
omask = ma.mask_or(omask, om1)
omask = ma.mask_or(omask, om2)
#i_index = omask.nonzero()[1]
#j_index = omask.nonzero()[0]
#print(len(i_index), len(j_index), len(omask.nonzero()) )

#mask = true if it is possible to have icing -- negate omask
mask = ~omask
i_index = mask.nonzero()[1]
j_index = mask.nonzero()[0]
npts = len(i_index)
#print(len(i_index), len(j_index), len(mask.nonzero()) )
#print(i_index.max(), j_index.max())

#exit(0)

histogram = np.zeros(8000)
rate_axis = np.zeros(len(histogram))

sum = 0.0
sumsq = 0.0
sumarea = 0.0
icing_plus = 0.0

frun = open('running_input','rb')
binary = frun.read()

dtime = int(3)
for hour in range(0, 80*dtime + 1, dtime):
  #print("hour = ",hour, flush = True)
  tau = int(hour / dtime)
  t2m = to2d_beta(binary, ny, nx, 3*tau+0)
  u10 = to2d_beta(binary, ny, nx, 3*tau+1)
  v10 = to2d_beta(binary, ny, nx, 3*tau+2) 

# transform units, derive quantities:
  if (t2m.max() > 150):
    t2m -= 273.15
  v10 *= v10
  u10 *= u10
  speed = (u10+v10)
#  speed = np.sqrt(speed)
#From pcolormesh sample ------------------------------------------
#  t2m -= sst
#  levels = MaxNLocator(nbins=15).tick_values(t2m.min(), t2m.max())
#  cmap = plt.get_cmap('PiYG')
#  norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
#  fig, ax0 = plt.subplots(nrows=1)
#
#  ax0.set(xlabel = "Longitude")
#  ax0.set(ylabel = "Latitude")
#  ax0.set_title('t2m-surface')
#
#  im = ax0.pcolormesh(lons, lats, t2m, cmap=cmap, norm=norm, alpha = 99.0)
#  fig.colorbar(im, ax=ax0)
#
#  plt.show()
#  exit(0)
#---------------------------


# main loop:
  for k in range (0,npts):
#note indices are swapped in order by the masking
      i = i_index[k]
      j = j_index[k]

      if (t2m[j,i] > 0 or t2m[j,i] < -40.0 ) :
        icing_rate[j,i] = 0.0
        icing_plus = 0.0
      else :
        speed[j,i] = sqrt(speed[j,i])
        PR = speed[j,i]*(tf - t2m[j,i])/(1.+.4*(sst[j,i] - tf))
        icing_rate[j,i] = PR*(icing_a + icing_b*PR + icing_c*PR*PR)
        PRplus = (2.+speed[j,i])*(tf - (t2m[j,i]-2.) )/(1.+.4*( max(tf, (sst[j,i]-0.5)) - tf))
        icing_plus = PRplus*(icing_a + icing_b*PRplus + icing_c*PRplus*PRplus)

      if (icing_plus > 0 ) :
        #mapper.locate(j, i, ll)
        #print ("grid ", "{:3d}".format(hour), "{:7.3f}".format(ll.lat), 
        #          "{:7.3f}".format(ll.lon), "{:6.2f}".format(icing_rate[j,i]), 
        #          "{:6.2f}".format(icing_plus) )

        irate = round(icing_rate[j,i]*10.0)
        if (irate >= 0):
          sum     += icing_rate[j,i] * mapper.cellarea(j,i)
          sumsq   += icing_rate[j,i] * icing_rate[j,i] * mapper.cellarea(j,i)
          sumarea += mapper.cellarea(j,i)
          histogram[int(irate)] += mapper.cellarea(j,i)

#From pcolormesh sample ------------------------------------------
    #levels = MaxNLocator(nbins=15).tick_values(icing_rate.min(), icing_rate.max())
  levels = (0,0.01,0.7,2.0, 4.0, 7.5, 13.5)
  cmap = plt.get_cmap('PiYG')
  norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)
  fig, ax0 = plt.subplots(nrows=1)
  
  ax0.set(xlabel = "Longitude")
  ax0.set(ylabel = "Latitude")
  ax0.set_title('Icing Rate (cm/hr)')
    
  im = ax0.pcolormesh(lons, lats, icing_rate, cmap=cmap, norm=norm, alpha = 99.0)
  fig.colorbar(im, ax=ax0)
    
  #plt.show()
  plt.savefig("b"+"{:03d}".format(dtime*hour) +".png")
  plt.close()
  #exit(0)
#----------------------------------------------------------------------

print ("average, rms of nonzero = ",sum / sumarea, sqrt(sumsq/sumarea))
histogram /= sumarea
light    = 0.0 # to 0.7 cm/hr
moderate = 0.0 # to 2.0 cm/hr
heavy    = 0.0 # to 4.0 cm/hr
extreme  = 0.0 # over 4.0 cm/hr (std.)
vheavy   = 0.0
vvheavy  = 0.0

for i in range (0,len(histogram) ):
  rate = float(i) / 10.0
  rate_axis[i] = rate;
  if (rate < 0.7):
    light += histogram[i]
  elif (rate < 2.0):
    moderate += histogram[i]
  elif (rate < 4.0):
    heavy += histogram[i]
  elif (rate < 7.5):
    vheavy += histogram[i]
  elif (rate < 13.5):
    vvheavy += histogram[i]
  else:
    extreme += histogram[i]

  if (histogram[i] > 0):
    print ("hist", i/10.0, histogram[i])

print ("low-heavy ", light, moderate, heavy, light+moderate+heavy)
print ("vh-extreme ", vheavy, vvheavy, extreme)
print ("all ",light + moderate + heavy + vheavy + vvheavy + extreme)

#----------------------------------------------------------------------
fig, ax = plt.subplots()
ax.set(xlabel = "Icing rate (cm/hr)")
ax.set(ylabel = "Fraction of area with any icing")
ax.plot(rate_axis[0:135], histogram[0:135])
ax.grid()
plt.savefig("b.png")
plt.close()

