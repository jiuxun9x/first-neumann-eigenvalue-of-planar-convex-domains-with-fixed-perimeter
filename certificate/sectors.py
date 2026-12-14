"""The nine rows of common trial functions for six sectors. All units are exact integers."""
import os
import shutil
from pathlib import Path
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
# d_min,d_max,m_min,m_max,M_min,template,short/marked bound (for 0-3)
RANGES=[
 (78,198,954,1858,1944,0,-118,600),
 (198,358,954,1794,1944,1,-120,610),
 (358,558,954,1774,1944,2,-190,960),
 (558,678,990,1750,1944,3,-260,1310),
 (678,818,1030,1735,1944,3,-260,1310),
 (818,898,1090,1730,1944,4,4690,-240,-2310,-230,-1100,-800),
 (898,958,1110,1730,1944,4,4690,-240,-2310,-230,-1100,-800),
 (958,1000,1150,1710,1980,5,4810,-250,-2110,-780,-940,-720),
 (1000,1100,1180,1700,2000,6,0,-520,-1830,-640,-855,0),
 (1100,1140,1235,1655,2070,7,8160,-3470,-2060,-2400,-2720,2500),
 (1140,1188,1260,1640,2100,8,6910,-2710,-1600,-2100,-2270,1780)]
VALLEY=[(1180,1480,4720,-860),(1480,1500,4650,-800),(1500,1520,4620,-770),
        (1520,1540,4590,-740),(1540,1560,4555,-705),(1560,1580,4520,-670),
        (1580,1600,4480,-625),(1600,1700,4450,-590)]
def partition(rows,left,right):
    assert rows[0][0]==left and rows[-1][1]==right
    assert all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
    assert all(a[0]<a[1] for a in rows)

def boxes():
    partition(RANGES,78,1188)
    jobs=[]
    for lo,hi,a,b,c,p,*score in RANGES:
        if p<4:
            # No shifts. The same lower bound applies on every unmarked sector
            # after combining short and long ranges.
            z,h=score
            assert h>=z and h+5*z==10
            if lo!=678:jobs.append((p,0,z,a,b,c,2456,0,lo))
            jobs.append((p,0,h,a,b,c,2456,lo,hi))
            continue
        assert lo*2>1188 and len(score)==6
        if p==6:
            partition(VALLEY,a,b)
            for l,u,s,t in VALLEY:
                assert s+t+sum(score[1:5])>=5
                jobs.extend([(p,0,s,l,u,c,2456,lo,hi),(p,5,t,l,u,c,2456,0,1188-lo)])
        else:
            assert sum(score)==10
            jobs.append((p,0,score[0],a,b,c,2456,lo,hi))
        if lo!=898:
            for j in range(1,5 if p==6 else 6):
                jobs.append((p,j,score[j],a,b,c,2456,0,1188-lo))
    # Wider ranges retained from an adjacent table cover all smaller subsets.
    assert RANGES[3][2:]==(990,1750,1944,3,-260,1310)
    assert RANGES[4][2:]==(1030,1735,1944,3,-260,1310)
    assert RANGES[5][3:]==RANGES[6][3:] and RANGES[5][2]<=RANGES[6][2]
    assert [sum(job[0]==p for job in jobs) for p in range(9)]==[2,2,2,3,7,6,20,6,6]
    roots=sum(((b-a+19)//20)*((e-c+19)//20)*((h-l+19)//20)
              for _,_,_,a,b,c,e,l,h in jobs)
    assert len(jobs)==54 and roots==279116
    return jobs
def build(exe):
    subprocess.run([os.environ.get('CXX',shutil.which('g++-15') or 'g++'),'-std=c++17','-O3','-fopenmp',
        '-fno-fast-math','-ffp-contract=off','-frounding-math','-fno-associative-math',
        str(HERE/'sectors.cpp'),'-o',str(exe)],check=True)
def main():
    if not __debug__: raise RuntimeError('Enable Python assertions')
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'verify'
        build(exe)
        os.environ.setdefault('OMP_NUM_THREADS','5')
        jobs=boxes()
        for i,row in enumerate(jobs,1):
            print(f'{i}/{len(jobs)}',*row,flush=True)
            subprocess.run([str(exe),*map(str,row)],check=True)
        print('PASS',len(jobs),'six-sector boxes')
if __name__=='__main__':main()
