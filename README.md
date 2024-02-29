# Topological Nonnegative Matrix Factorization
## This repository can be used to produce the results for the paper entitled 'Analyzing Single Cell RNA Sequencing with Topological Nonnegative Matrix Factorization', published in the Journal of Computational and Applied Mathematics. [[link](https://www.sciencedirect.com/science/article/pii/S0377042724000918?via%3Dihub)]([doc:linking-to-pages#anchor-links](https://doi.org/10.1016/j.cam.2024.115842))


## Requirement
* numpy,scikit-learn, scipy
* wget to download the data
* The updating scheme only uses basic matrix multiplication, so any recent version should be ok.
```
pip install numpy scikit-learn wget scipy
```


## Running the Code
* main_tnmf.py
  * Computes the topological nonnegative matrix factorization
  * --data [DATA NAME]
  * --method [METHOD]
    * choose between krTNMF, rTNMF, kTNMF, TNMF. Refer to Table 1 of the paper for the abbreviation
  * --n_neighbors [N_NEIGBORS]
    * Number of neighbors to consider for the cutoff based filtration. Default is 8
  * --weights [WEIGHTS]
    * The weights associated to each filtration. Input a list, such as 1,0,1,0,1,0,1,0.
    * The weights will be normalized to 1 in the code
  * --l [LAMBDA]
    * Hyperparameter for GNMF and rGNMF. lambda = 10^l. Default is 0
* For krTNMF
```
python main_tnmf.py --data GSE75748time --method krTNMF --weights 1,0,1,0,1,0,1,1 --l 0
```
* For rTNMF
```
python main_tnmf.py --data GSE75748time --method rTNMF --weights 1,0,1,0,1,0,1,1 --n_neighbors 8 --l 0
```
* For kTNMF
```
python main_tnmf.py --data GSE75748time --method kTNMF --weights 1,0,1,0,1,0,1,1 --l 0
```
* For TNMF
```
python main_tnmf.py --data GSE75748time --method TNMF --weights 1,0,1,0,1,0,1,1 --n_neighbors 8 --l 0
```


* main_nmf_benchmark.py
  * Computes the NMF, rNMF, GNMF and rGNMF for the given data.
  * python main_nmf_benchmark.py --data [DATA NAME]
  * The default is set to GSE75748time, but you can change it using the below example.
```
python main_nmf_benchmark.py --data GSE75748time
```


## Content:
* main_nmf_benchmark.py
  * computes NMF, rNMF, GNMF and rGNMF
* main_tnmf.py
  * Computes the krTNMF, rTNMF, kTNMF, TNMF
* ./SingleCellDataProcess/
  * Processed the scRNA-seq data
* ./initilization/
  * Contains the nndsvda initialization, which was modified from sklearn's nndsvda
* ./algorithm/
  * contains all the code

## Contact
This repository is managed by Yuta Hozumi, hozumiyu@msu.edu

I will be moving to Georgia Institute of Technology starting next semster. Email will be updated.

## Citation
@article{HOZUMI2024115842,
title = {Analyzing single cell RNA sequencing with topological nonnegative matrix factorization},
journal = {Journal of Computational and Applied Mathematics},
volume = {445},
pages = {115842},
year = {2024},
issn = {0377-0427},
doi = {https://doi.org/10.1016/j.cam.2024.115842},
url = {https://www.sciencedirect.com/science/article/pii/S0377042724000918},
author = {Yuta Hozumi and Guo-Wei Wei},
keywords = {Algebraic topology, Persistent Laplacian, ScRNA-seq, Dimensionality reduction, Machine learning},
abstract = {Single-cell RNA sequencing (scRNA-seq) is a relatively new technology that has stimulated enormous interest in statistics, data science, and computational biology due to the high dimensionality, complexity, and large scale associated with scRNA-seq data. Nonnegative matrix factorization (NMF) offers a unique approach due to its meta-gene interpretation of resulting low-dimensional components. However, NMF approaches suffer from the lack of multiscale analysis. This work introduces two persistent Laplacian regularized NMF methods, namely, topological NMF (TNMF) and robust topological NMF (rTNMF). By employing a total of 12 datasets, we demonstrate that the proposed TNMF and rTNMF significantly outperform all other NMF-based methods. We have also utilized TNMF and rTNMF for the visualization of popular Uniform Manifold Approximation and Projection (UMAP) and t-distributed stochastic neighbor embedding (t-SNE).}
}

## Related paper
We also have a PCA implementation of our persistent Laplacian
@article{cottrell2023k,
  title={K-Nearest-Neighbors Induced Topological PCA for Single Cell RNA-Sequence Data Analysis},
  author={Cottrell, Sean and Hozumi, Yuta and Wei, Guo-Wei},
  journal={ArXiv},
  year={2023},
  publisher={arXiv}
}
