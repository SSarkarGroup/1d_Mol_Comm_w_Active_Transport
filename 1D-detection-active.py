import os
import numpy as np
import random
from math import *
import multiprocessing
import argparse
#-------------------------#
parser = argparse.ArgumentParser(description='Create some output files')
parser.add_argument('output_file', type=str, help='The name of the output folder')
args = parser.parse_args()
foldername = args.output_file
#------------------------#
def at_source(idx):
    if idx == 0:
        return True
    else:
        return False

def at_sink(idx,L):
    if idx == L:
        return True
    else:
        return False
    
def at_relay(idx,relayIdx):
    if np.any(relayIdx==idx):
        return True
    else:
        return False 

def next_move(idx,L,kf,kb,relayIdx,loc):
    if at_source(idx):
        if loc[idx+1] == 0:
            move = +1
        else:
            move = 0
    elif at_relay(idx,relayIdx):
        if loc[idx+1] == 0:
            move = +1
        else:
            move = 0
        
        # print(idx,loc[idx],loc[idx+1],move)
    elif idx == L - 1:
        if loc[idx - 1] == 1:
            move = +1
        else:
            p = np.random.rand()
            if p < kf/(kf+kb):
                move = +1
            else:
                move = -1
    else:
        if idx < L-1:
            if loc[idx+1] == 1 and loc[idx - 1] == 0:
                move = -1
            elif loc[idx+1] == 0 and loc[idx - 1] == 1:
                move = + 1
            elif loc[idx+1] == 1 and loc[idx - 1] == 1:
                move = 0
            else:
                p = np.random.rand()
                if p < kf/(kf+kb):
                    move = +1
                else:
                    move = -1
    return move
def generate_randomized_list(n1, n2):
    # Create a list with n1 'A's and n2 'P's
    result_list = ['A'] * n1 + ['P'] * n2
    
    # Randomize the positions of elements in the list
    random.shuffle(result_list)
    
    return result_list
#------------------------#
L = 512
nSample = 10000
nRelay = 0
#-------Particle type details--------#


#---------- relay details --------# 
relayIdx = []
if nRelay >= 1:
    for i in range(1,nRelay+1):
        loc = int(i*L/(nRelay+1))
        relayIdx.append(loc)
relayIdx = np.array(relayIdx)
#print(relayIdx)
#------------- plist ----------#
'''
ep = 0.0025
plist = list(np.arange(0.51,0.52,ep))
ep = 0.01
plist.extend(list(np.arange(0.52,1.0,ep)))
'''
plist = [0.5,1.0]
#print('Active Probs: ',plist[1])
#print('Passive Probs: ', plist[0])
#------------------------#

#count = 1000

def loop_run(args):
    start, end = args
    for n in range(start,end,10):
        #print('Number of active particles: ',n)
        particletype = generate_randomized_list(n, nSample+1-n)
        #print(n)
        #print(nSample)
        #print(particletype)
        #count = count + 1
        #np.random.seed(count)
        steps = np.zeros((nSample,1))
    
        # Sample firing time interval from exponential distribution. Min interval = 1
        dTsource = np.round(1 + np.random.exponential(scale=100,size=(nSample,1)))
        #print('dTsource length:', len(dTsource))
        Tsource = np.array([0])
        Tsource = np.append(Tsource,np.cumsum(dTsource))
        Tnext = np.cumsum(dTsource)
        #Tnext = np.append(Tnext,[1e100])
        
        # Array to store the detection time
        Tsink = np.zeros(Tsource.shape)
        
        # Array to store the time to reach a relay
        Trelay = -np.ones((Tsource.size,nRelay))

        dissipation = np.zeros(Tsource.shape)

        ptypelist = []

        idxlist = [0]
        nidx = 1
        disslist = [0]
        loc = np.zeros((L,1)).flatten().astype(int)
        loc[0] = 1
        pid = -1*np.ones((L,1)).flatten().astype(int)
        pid[0] = 0
        nabs = 0
        nfired = 1
        ptypelist.append(particletype[nfired-1])
        tnext = Tnext[0]
        nStep = 0
        #print('Number of firing times: ',len(Tsource))
        #print(Tnext)
        
        while 1:
            if nabs == nSample:
                break

            while 1 :
                #print('No. of fired: ', nfired)
                #print('No. of absorbed: ', nabs)
                nStep = nStep + 1
                nidx = len(idxlist)
                delFlag = False
                # print(idxlist)
                location = []
                for j in range(nidx):
                    idx = idxlist[j]
                    # location.append([j,idx,pid[idx],loc[idx]])
                    # print('1:',nidx,nStep,idx)
                    loc[idx] = 0
                    currPid  = pid[idx]
                    pid[idx] = -1  
                    # Get probability
                    if ptypelist[j] == 'A':
                        kf = plist[1]
                        kb = 1 - kf
                    if ptypelist[j] == 'P':
                        kf = plist[0]
                        kb  = 1 - kf
                    # Sample next move of the jth molecule based on the present config
                    move = next_move(idx,L,kf,kb,relayIdx,loc)
                    # Update the position of the jth molecule
                    idx  = idx + move
                    # Update the list of position
                    idxlist[j] = idx
                    
                    # Calculate dissipation (ignore for now)
                    #if move == 1:
                    #    disslist[j] += kf*log(kf/kb)
                    #elif move == -1:
                    #    disslist[j] += kb*log(kb/kf)
                        
                    if idx < L:
                        # Update the location array 
                        loc[idx] = 1
                        # Update the molecule ID array
                        pid[idx] = currPid
                        # If the molecule was at a relay
                        # store the time to reach that relay
                        #
                        if at_relay(idx,relayIdx):
                            # Find out which relay 
                            whichRelay = np.where(relayIdx==idx)[0][0]
                            if Trelay[pid[idx],whichRelay] == -1:
                                # print(pid[idx],whichRelay)
                                Trelay[pid[idx],whichRelay] = nStep
                                
                    # Check if the molecule has reached the detector
                    # If it has reached the detector, absorb it.
                    # Absorb: Increase the count nabs and flag the
                    # jth molecule for deletion.
                    #
                    if at_sink(idx,L):
                        #print("At sink: ", nStep)
                        Tsink[nabs] = nStep
                        nabs += 1
                        #if nabs%20 == 0:
                        #    print(nabs)
                        delID = j
                        delFlag = True
                        
                        # If it is the only molecule in the channel
                        # jump to the next firing event
                        #
                        if nidx == 1:
                            nStep = tnext
                            break;
                    
                    # For loop ends 
                
                # print(nStep, ': ', location)
                
                # Delete the jth molecule 
                #
                if delFlag:
                    del idxlist[delID]
                    #diss = disslist.pop(delID)
                    #dissipation[nabs-1] = diss
                
                # Fire a new molecule if the simulation time 
                # is equal or greater than next firing time.
                # Fire if and only if the first site is empty
                # If not empty continue. Once it becomes empty,
                # fire. Update Tsource with the new firing time. 
                
                if nStep >= tnext and loc[0] == 0:
                    #print("Enter the loop.")
                    #print(nfired,nStep,tnext,nabs,len(idxlist))
                    if nfired < nSample + 1:
                        # if (nStep > tnext):
                        Tsource[nfired-1] = nStep
                        pid[0] = nfired
                        # print('4:',nfired,nSample+1,pid[0])
                        idxlist.append(0)
                        #disslist.append(0)
                        loc[0] = 1
                        tnext = Tnext[nfired-1]
                        nfired += 1
                        ptypelist.append(particletype[nfired-1])
                    break;
        
                #if nStep%10000 == 0:
                    #print(nStep)
        #print(Tsource)
        #print('Trelay = ',Trelay.astype(int))
        #print('Tsink = ', Tsink)
        #------------------------#
        #print('Simulation ends! %d'%(n))
        np.savez(os.path.join(foldername,"Detection_Time_1D_lattice_L%d_P%0.3f_A%0.3f_nRelay%d_n%d.npz"%(L,plist[0],plist[1],nRelay,n)),
                tSource=Tsource,tSink=Tsink,tRelay=Trelay,nRelay=nRelay,
                fwdRate=plist,L=L)


os.makedirs(foldername, exist_ok=True)

# Define the ranges
ranges = [(start, start+2500) for start in range(1, 10001, 2500)]

# Create a pool of workers
with multiprocessing.Pool() as pool:
    # Map the function to the ranges
    pool.map(loop_run, ranges)