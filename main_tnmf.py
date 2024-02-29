# -*- coding: utf-8 -*-
"""
Created on Thu Jun 29 14:37:34 2023

@author: yutah
"""

import numpy as np
from algorithm.auxilary import load_X, load_y, drop_sample, makeFolder
from algorithm.clustering import computeClusteringScore
from algorithm.gnmf import GNMF
from algorithm.rgnmf import rGNMF
from algorithm.initialization import initialize
from algorithm.pl_graph import computePersistentLaplacian
from algorithm.pl_graph_cutoff import computePersistentLaplacian_cutoff
import argparse


data_path = './SingleCellDataProcess/data/' 
data_process_path = './SingleCellDataProcess/'
init_path = './initialization/'


parser = argparse.ArgumentParser(description='Topological Nonnegative matrix factorization. There are 2 primary types, the TNMF and rTNMF. Additionally, 2 subtypes, the k-NN based filtration, and the cutoff based persistent Laplacian')
parser.add_argument('--data', type=str, default = 'GSE75748time',
                    help='data name. Refer to Table 3 for the available data')
parser.add_argument('--method', type=str, default = 'krTNMF',
                    help = 'Choose between krTNMF, rTNMF, kTNMF or TNMF. Refer to Table 1 for the full name.')
parser.add_argument('--n_neighbors', type=int, default = 8,
                    help = 'Number of neighbors to consider for filtration based persistent Laplacian. This will not play a role in k-NN based filtration')
parser.add_argument('--weights', type=str, default = '1,0,1,0,1,0,1,1',
                    help = 'Weights for each filtration. This will be normalized in the code.')
parser.add_argument('--l', type=float, default = 0,
                    help = 'The hyperparameter for the graph regularized NMF. The parameter will be set to 10**l')
args = parser.parse_args()




weights = args.weights.split(',')
weights = np.array(weights).astype(float)
l = 10**args.l

X = load_X(args.data, data_path, data_process_path)
y = load_y(args.data, data_path, data_process_path)
if args.data != 'GSE57249':   #GSE57249 does not have enough data to drop.
    X, y = drop_sample(X, y)

X = np.log10(1+X)
X = X/ np.linalg.norm(X, axis = 0) [None , :]    
n_clusters = np.unique(y).shape[0]

M, N = X.shape
    


W, H = initialize(init_path, args.data, X)
print('Dimension of W:', W.shape)
print('Dimension of H:', H.shape)
if args.method == 'kTNMF':
    print('Compute kTNMF')
    L, A, D = computePersistentLaplacian(X.T, weights)
    myNMF = GNMF(n_components = W.shape[1], l = l)
    W, H = myNMF.fit_transform(X, W, H, L, A, D)
elif args.method == 'TNMF':
    print('Compute TNMF')
    L, A, D = computePersistentLaplacian_cutoff(X.T, args.n_neighbors, weights)
    myNMF = GNMF(n_components = W.shape[1], l = l)
    W, H = myNMF.fit_transform(X, W, H, L, A, D)
elif args.method == 'krTNMF':
    print('Compute krTNMF')
    L, A, D = computePersistentLaplacian(X.T, weights)
    myNMF = rGNMF(n_components = W.shape[1], l = l)
    W, H = myNMF.fit_transform(X, W, H, L, A, D)
elif args.method == 'rTNMF':
    print('Compute rTNMF')
    L, A, D = computePersistentLaplacian_cutoff(X.T, args.n_neighbors, weights)
    myNMF = rGNMF(n_components = W.shape[1], l = l)
    W, H = myNMF.fit_transform(X, W, H, L, A, D)

Ht = H.T
ari_nmf, nmi_nmf, purity_nmf, acc_nmf, LABELS = computeClusteringScore(Ht, y, max_state = 1)
    
  

print('Scores for %s \n'%args.data )

print('Method \t ARI \t\t NMI \t\t Purity \t ACC \n')
print('%s \t %.4f \t %.4f \t %.4f \t %.4f'%(args.method ,ari_nmf.round(4),nmi_nmf.round(4), purity_nmf.round(4), acc_nmf.round(4)))