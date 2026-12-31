"""Optional local exact lookup table for fixed 31-base matches. Requires a C++17 compiler."""
import sys,tempfile,subprocess,ctypes as ct
from pathlib import Path
with tempfile.TemporaryDirectory() as build:
    target=Path(build)/'lookup.so'
    src=Path(__file__).resolve().with_name('rna_lookup.cpp')
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC',str(src),'-o',str(target)],check=True)
    lib=ct.CDLL(str(target))
ptr=ct.c_void_p
lib.create_index.restype=ptr
lib.drop_index.argtypes=[ptr]
lib.drop_index.restype=None
lib.add_marker.argtypes=[ptr,ct.c_char_p,ct.c_int]
lib.count_markers.argtypes=[ptr,ct.c_char_p,ct.c_int,ct.POINTER(ct.c_int)]

class Automaton:
    def __init__(self):
        self.raw=lib.create_index()
        self.look=[]
        self.buf=(ct.c_int*500)()
    def __del__(self):
        if self.raw:lib.drop_index(self.raw)
    def add_word(self,w,tag):
        assert len(w)==31
        status=lib.add_marker(self.raw,w.encode('ascii'),len(self.look))
        assert status==1
        self.look.append(tag)
    def make_automaton(self):pass
    def __len__(self):return len(self.look)
    def iter(self,word):
        n=len(word)
        if 2*n>len(self.buf):self.buf=(ct.c_int*(2*n+60))()
        k=lib.count_markers(self.raw,word.encode('ascii'),n,self.buf)
        return [(self.buf[i],self.look[self.buf[i+1]]) for i in range(0,k,2)]
