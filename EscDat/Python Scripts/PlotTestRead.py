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

#Load script file path, search for folders etc with ".d", make a list out of all the data folders within the project folder) 
# file_path = os.path.abspath()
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
q = conn.execute("SELECT XIndexPos FROM MaldiFrameInfo ORDER BY Frame")
framexs = q.fetchall()
q = conn.execute("SELECT YIndexPos FROM MaldiFrameInfo ORDER BY Frame")
frameys = q.fetchall()
#obtain Metadata from MSI file. Row = Upper MZ limit
q = conn.execute("SELECT Value  FROM GlobalMetaData")
row = q.fetchall()
meta = dict(conn.execute("SELECT Key, Value FROM GlobalMetadata").fetchall())  # FIX 2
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
xx=abs(xx-max(xx))+1  # FIX 1: match MATLAB 1-based mirrored columns
#yy=abs(yy-max(yy))

print(sys.argv[2])


# This is where it all starts from the indices from MATLAB
#try:
filename = sys.argv[2]
#except:
print(filename)

#Get percentage of (skip skippy out of 100)
try:
  useperc = int(sys.argv[4])
except:
  useperc = 1 # Use all

skippy=useperc-1

cellcount=0        
mis=0
total_intensity = np.zeros_like(mass_axis)

with open(filename) as eventfile:
    for line1 in eventfile:
        cellcount+=1
#        print(cellcount)
        '''
         4 lines per event
         line 1: event ID space # of pixels NP
         line 2: NP weight factors
         line 3: NP X values from MATLAB shifted to 1,1
         line 4: NP Y values from MATLAB shifted to 1,1
        '''

        #info=[int(i) for i in line1.split()]
        info=line1.split()
        line2=eventfile.readline()
        weights=[float(i) for i in line2.split()]
        line3=eventfile.readline()
        X=[int(i) for i in line3.split()]
        line4=eventfile.readline()
        Y=[int(i) for i in line4.split()]
        print('\ninfo ',line1,'Weights ', weights,'\nX ',X,'\nY',Y)

        for i in range(0,len(X)):
            xxx=np.asarray(np.where(xx==X[i]))
            yyy=np.asarray(np.where(yy==Y[i]))
            print(i+1,' of ',len(X))
            try:
              specno=np.ndarray.item(np.intersect1d(xxx[0,:],yyy[0,:]))+1
              print(specno)
              indices, intensities = td.readLineSpectrum(specno)  
              mzs = td.indexToMz(specno, indices)
              mass_axis_indices = np.array(np.round((mzs - lower_mz) * 100), dtype=int)
              keep = (mass_axis_indices >= 0) & (mass_axis_indices < len(total_intensity))  # FIX 5
              mass_axis_indices, intensities = mass_axis_indices[keep], np.asarray(intensities)[keep]
              total_intensity[mass_axis_indices] += intensities*weights[i]
            except:
              mis+=1   
              print('No pixel at ',X[i],Y[i])
#              print('Specno ',specno)
              sys.stdout.flush()
# Skip lines(cells) if requested
        for skip in range(0,skippy): 
          print('Skipping spectrum')
          dummy1=eventfile.readline()
          dummy2=eventfile.readline()
          dummy3=eventfile.readline()
          dummy4=eventfile.readline()


eventfile.close()

try:
  outfile = sys.argv[3]
except:
  outfile=ntpath.dirname(filename)+'\ROIsSummedSpectrum.txt'
  print(outfile)

with open(outfile,'w') as ofile:
    for i in range(0,len(mass_axis)):
        ofile.write(f"{round(mass_axis[i],2)} {round(total_intensity[i],2)}\n")


        
        
    