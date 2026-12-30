# crosscheck.py: a k X n strip and an n X k strip have the same tilings, so the columns must agree where they meet
B={k:[int(l.split()[1]) for l in open(f'b-files/b{a}.txt')] for k,a in ((6,'359022'),(8,'359024'),(9,'359025'),(10,'359026'))}
for k in B:
    for j in B:
        if j>k: assert B[k][j]==B[j][k],(k,j); print(f'T({k},{j}) = T({j},{k}) = {B[k][j]}')
