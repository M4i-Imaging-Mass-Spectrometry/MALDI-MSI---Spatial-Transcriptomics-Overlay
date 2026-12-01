# -*- coding: utf-8 -*-
"""
Created on Wed Mar 29 14:43:28 2023

@author: g.eijkel

"""
import os
import numpy as np
import pandas as pd
import sqlite3
import matplotlib.pyplot as plt
from tsfdata import TsfData
from PIL import Image
from matplotlib import cm
from scipy import linalg as LA
from progressbar import progressbar
from progress.bar import Bar
import ntpath
import mat73
import scipy.io as sio


import sys

filenaam = sys.argv[1]

print(filenaam)

data_file_path = filenaam
td = TsfData(data_file_path)

conn = td.conn
# Get total frame count: (number of mass spectra)
q = conn.execute("SELECT COUNT(*) FROM Frames")
row = q.fetchone()
N = row[0]
print("Analysis has {0} frames.".format(N))
# FIX 3: read positions in frame order explicitly (row order is not guaranteed)
q = conn.execute("SELECT XIndexPos FROM MaldiFrameInfo ORDER BY Frame")
framexs = q.fetchall()
q = conn.execute("SELECT YIndexPos FROM MaldiFrameInfo ORDER BY Frame")
frameys = q.fetchall()
#obtain Metadata from MSI file. Row = Upper MZ limit
q = conn.execute("SELECT Value  FROM GlobalMetaData")
row = q.fetchall()
# FIX 2: look the mass range up by key instead of by row position
meta = dict(conn.execute("SELECT Key, Value FROM GlobalMetadata").fetchall())
upper_mz = int(float(meta["MzAcqRangeUpper"]))
lower_mz = int(float(meta["MzAcqRangeLower"]))
mass_axis = np.linspace(lower_mz, upper_mz, (upper_mz - lower_mz) * 100)
#NP zeroes with 
total_intensity = np.zeros_like(mass_axis)
tics =  np.empty(N)

Xen=np.asarray(framexs)
Yen=np.asarray(frameys)

# Translate to 0
xx=Xen-min(Xen)+1
yy=Yen-min(Yen)+1
# Mirror x and y
# FIX 1: MATLAB writes 1-based mirrored columns (frameX = maxX - X + 1); the original
# abs(xx-max(xx)) gave 0-based values and read the neighbouring pixel for every cell.
xx=abs(xx-max(xx))+1
#yy=abs(yy-max(yy))


print(sys.argv[2])

# This is where it all starts from the indices from MATLAB
filename = sys.argv[2]
print(filename)

cellcount=0        
mis=0
total_intensity = np.zeros_like(mass_axis)

# Read peaklist

peaklist=sys.argv[3]
print(peaklist)

try:
    ppdict=mat73.loadmat(peaklist)
    print('mat73 read')
except:
    ppdict=sio.loadmat(peaklist)
    print('alternative sio read')

pars=ppdict.get('pars')
peek=ppdict.get('peek').astype(int)
mzreso=ppdict.get('mzreso')
pwindow=ppdict.get('pwindow').astype(int)


# last line of "filename" stores total # of cell events in file
with open(filename, 'r') as f:
    last_line = int(f.readlines()[-1])
print(last_line,'events')
f.close()
#
# Create peakpicked spectra, one per cell/nucleus
# pre-allocate memory
#
#
npat=last_line
lastp=len(pwindow)
nvar=int(lastp)
main=np.zeros((last_line,nvar))
specnumr = np.zeros(npat) 
speccat = np.zeros(npat) 
specX = np.zeros(npat) 
specY = np.zeros(npat) 
specnames=[]      
eventfile = open(filename,'r')
#with open(filename) as eventfile:
for linecount in range(0,last_line):
 #   for line1 in eventfile:
        #Initialize spectrum
        spectrum = np.zeros_like(mass_axis)
        print(cellcount+1, 'of', last_line)
        '''
         4 lines per event
         line 1: event ID space # of pixels NP
         line 2: NP weight factors
         line 3: NP X values from MATLAB shifted to 1,1
         line 4: NP Y values from MATLAB shifted to 1,1
        '''
        line1=eventfile.readline()
        info=line1.split()
        
#        info=[int(i) for i in line1.split()]
        # Save original sequence number from QuPath file as specnumr and id!!!!!
        specnumr[cellcount]=info[0]
        speccat[cellcount]=info[3]
        specnames.append(info[2])
        line2=eventfile.readline()
        weights=[float(i) for i in line2.split()]
        line3=eventfile.readline()
        X=[int(i) for i in line3.split()]
        line4=eventfile.readline()
        Y=[int(i) for i in line4.split()]
        print('info ',info,'\nWeights ', weights,'\nX ',X,'\nY',Y,'\nCat',info[3])

        for i in range(0,len(X)):
            xxx=np.asarray(np.where(xx==X[i]))
            yyy=np.asarray(np.where(yy==Y[i]))
            try:
              specno=np.ndarray.item(np.intersect1d(xxx[0,:],yyy[0,:]))+1
              print(specno)
              indices, intensities = td.readLineSpectrum(specno)  
              mzs = td.indexToMz(specno, indices)
              mass_axis_indices = np.array(np.round((mzs - lower_mz) * 100), dtype=int)
              # FIX 5: drop peaks outside the grid instead of losing the whole pixel via the bare except
              keep = (mass_axis_indices >= 0) & (mass_axis_indices < len(spectrum))
              mass_axis_indices, intensities = mass_axis_indices[keep], np.asarray(intensities)[keep]
              spectrum[mass_axis_indices] += intensities*weights[i] # full reso profile
            except:
              mis+=1   
              print('No pixel at ',X[i],Y[i])
              sys.stdout.flush()
        # Integrate over pwindow
        for k in range(0,nvar):
            main[cellcount,k]=main[cellcount,k]+sum(spectrum[pwindow[k,0]-1:pwindow[k,1]])  # FIX 4: pwindow is MATLAB 1-based inclusive
        specX[cellcount]=np.average(X)
        specY[cellcount]=np.average(Y)
        cellcount+=1

eventfile.close()


try:
  outfile = sys.argv[4]
except:
  outfile=ntpath.dirname(filename)+os.sep+'ROI_Spectra.mat'
  print(outfile)
resox = npat
resoy = 1
speclabel = 'o'
speclabels = np.repeat(speclabel, npat)

osta = 1
ostat = np.repeat(osta, npat)
# inactivate empty pixels
ostat[sum(main.T) == 0] = 3
fstat = np.ones((1, nvar))
mzreso = 0.01
firstmass=pars['firstmass']
mzz=(peek-1)*mzreso+firstmass.item()  # FIX 4: peek is MATLAB 1-based
featnames=mzz.astype('|S10')
featnums=mzz

X=specX
Y=specY

mdict = {'main': main, 'featnums': featnums, 'featnames': featnames,
               'ostat': ostat, 'fstat': fstat, 'nvar': nvar, 'npat': npat,
               'speccat': speccat, 'speclabels': speclabels,
               'specnumr': specnumr, 'specnames': specnames,
               'resox': resox, 'resoy': resoy, 'mzreso': mzreso, 'X': X, 'Y': Y}
print('saving %s' % outfile)
sio.savemat(outfile, mdict, appendmat=True, format='5',
            long_field_names=False, do_compression=True, oned_as='row')



        
        
    