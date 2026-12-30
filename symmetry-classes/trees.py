# trees.py: A350030 from symtree_sap (./symtree_sap 39 writes b350030.txt here) and A359522 = A131482 - A350030
from ext import load,report
T=load(); m=[int(l.split()[1]) for l in open('b350030.txt')]; t=[int(l.split()[1]) for l in open('../A131482-tree-polyominoes/b131482.txt')]
report('A350030',m,1,T); report('A359522',[a-b for a,b in zip(t,m)],1,T)
