"""Positive, negative and boundary controls plus a scalar cross-check.
python test_math.py (no downloads). The first pair of lines are the controls.
"""
from itertools import product
import numpy as np
from contrasts import assess


def exact(rows,direction):
    # Separate scalar implementation. Control and affected means each use two lines.
    (a,b),(c,d),(e,f),(g,h)=rows
    start=e+g-a-c
    end=f+h-b-d
    if direction>0:
        correct=e>max(a,c) and g>max(a,c)
        move=(e-f)>max(0,a-b,c-d) and (g-h)>max(0,a-b,c-d)
    else:
        correct=e<min(a,c) and g<min(a,c)
        move=(f-e)>max(0,b-a,d-c) and (h-g)>max(0,b-a,d-c)
    return correct and move and 2*abs(end)<=abs(start)


def run():
    examples=[
        ([(0,0),(1,1),(4,1),(5,1)],1,True),
        ([(0,0),(0,0),(4,1),(4,3)],1,True), # exactly half with unequal shifts
        ([(0,0),(0,0),(4,1),(4,3.01)],1,False),
        ([(0,0),(1,1),(4,1),(5,1)],-1,False),
        ([(2,2),(3,3),(-2,1),(-3,2)],-1,True),
        ([(1,0),(2,2),(3,2),(4,1)],1,False), # tied shift
        ([(1,4),(2,6),(3,4),(4,5)],1,False), # treated convergence from control motion
        ([(1,1),(2,2),(2,1),(5,2)],1,False), # tied starting values
        ([(1,4),(2,4),(4,4),(5,4)],1,False)] # zero shift in one affected line
    for rows,d,gold in examples:
        assert exact(rows,d)==gold,(rows,d,gold)
        assert assess(np.asarray(rows)[None,:,:],[d])['rule'][0]==gold
    grid=np.asarray(list(product(range(4),repeat=8))).reshape(-1,4,2)
    total=0
    for direction in [1,-1]:
        pred=assess(grid,[direction]*len(grid))['rule']
        target=np.array([exact(v,direction) for v in grid])
        assert np.array_equal(pred,target)
        assert 0<pred.sum()<len(grid)
        total+=pred.sum()
    print('Boundary examples',len(examples),'grid comparisons',len(grid)*2,'passing',total)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run()
