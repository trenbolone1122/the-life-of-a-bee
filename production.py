"""Director's monitor and resumable offline exposure queue. All frame ids are at 60 Hz."""
import argparse
import datetime
import os
from pathlib import Path
import subprocess as sp
import time
import shutil
from concurrent.futures import ThreadPoolExecutor
from hashlib import blake2s

FPS=60
TIMES=[0,6,12,18,24,29,39,45,50,56,64,69,74,78]
EDGES=[FPS*n for n in TIMES]
N=EDGES[-1]
NAMES="cap meal hive liftoff turn garden arrival brush sip back share dusk next".split()
MARKS=[
    [0,39,100,182,227,258,325,359],
    [360,399,498,619,707],
    [720,810,918,984,1040,1079],
    [1080,1132,1195,1232,1268,1310,1380,1439],
    [1440,1490,1570,1640,1700,1739],
    [1740,1795,1860,1920,1996,2029,2080,2129,2170,2240,2319,2339],
    [2340,2396,2485,2573,2620,2664,2699],
    [2700,2748,2826,2900,2989],
    [3000,3061,3154,3247,3322,3359],
    [3360,3405,3460,3523,3580,3678,3750,3808,3839],
    [3840,3900,3965,4050,4139],
    [4140,4190,4250,4320,4402,4439],
    [4440,4480,4526,4587,4640,4679]
]
def run(cmd,**kwargs):
    sp.run([str(x) for x in cmd],check=True,**kwargs)

def stamp():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%H:%M:%SZ')

def photo(root,k):
    return root/('f_%05d.ppm'%k)

def valid(p,w,h):
    hdr=('P6\n%d %d\n255\n'%(w,h)).encode()
    if not p.exists() or p.stat().st_size!=w*h*3+len(hdr):
        return False
    with p.open('rb') as fp:
        return fp.read(len(hdr))==hdr

def verify(root,ids,w,h,deep):
    bad=[i for i in ids if not valid(photo(root,i),w,h)]
    if bad: raise RuntimeError(f'{len(bad)} absent or invalid: {bad[:20]}')
    if deep:
        def digest(k):
            return blake2s(photo(root,k).read_bytes(),digest_size=12).hexdigest()
        found={}
        with ThreadPoolExecutor(max_workers=4) as workers, (root/'checksums.tsv').open('w') as receipt:
            for i,b in zip(ids,workers.map(digest,ids)):
                if b in found:raise RuntimeError(f'Identical exposures {i} and {found[b]}')
                found[b]=i
                print(i,b,sep='\t',file=receipt)
    print(stamp(),len(ids),'verified',w,h,('including uniqueness' if deep else ''),flush=True)

def expose(args,ids,w,h,spix):
    d=args.dir
    need=[i for i in ids if args.force or not valid(photo(d,i),w,h)]
    if not need:return
    if shutil.disk_usage(d).free < (w*h*3+40)*len(need)+1200_000_000 and not args.force:
        raise RuntimeError('Insufficient space to finish this take')
    print(stamp(),len(need),'exposures from',need[0],'to',need[-1],w,h,spix,'spp',flush=True)
    t=time.monotonic()
    env=os.environ.copy()
    for k,v in dict(OMP_WAIT_POLICY='PASSIVE',SNOW_STATIC_CACHE='1',SNOW_SEGS='4',BEE_BUILD_THREADS='4',BEE_RENDER_THREADS='6',OMP_NUM_THREADS='6').items():
        env.setdefault(k,v)
    run([args.exe,w,h,spix,d,','.join(map(str,need))],env=env)
    verify(d,ids,w,h,False)
    print(stamp(),'sec/frame: %.3f'%((time.monotonic()-t)/len(need)),flush=True)

def encode(root,ids,rate,master,audio,crf,preset):
    # Review takes use links to a sparse set of native exposures; never interpolate frames.
    if rate==FPS and ids==list(range(N)):
        directory=root
    else:
        directory=root/'review'
        directory.mkdir(exist_ok=True)
        for j,k in enumerate(ids):
            p=photo(directory,j)
            if p.is_symlink():p.unlink()
            p.symlink_to(photo(root,k).absolute())
    cmd=['ffmpeg','-hide_banner','-nostdin','-loglevel','warning','-y','-framerate',rate,'-start_number',0,'-i',directory/'f_%05d.ppm']
    if audio:
        cmd+=['-i',audio,'-map','0:v','-map','1:a','-c:a','aac','-b:a','320k','-ac',2,'-ar',48000]
    cmd+=['-vf','fade=out:st=77.6:d=0.4,scale=in_range=full:out_range=tv:out_color_matrix=bt709:flags=lanczos+accurate_rnd+full_chroma_int,format=yuv420p',
          '-c:v','libx264','-preset',preset,'-crf',crf,'-threads',10,
          '-x264-params','keyint=120:min-keyint=12:aq-mode=3:aq-strength=0.78:deblock=-1,-1',
          '-color_range','tv','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709',
          '-movflags','+faststart','-t','%.6f'%(len(ids)/rate),'-metadata','title=The Life of a Bee',master]
    run(cmd)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['proof','animatic','render','verify','encode','select'])
    p.add_argument('--shots',nargs='+',type=int,choices=range(13),default=list(range(13)))
    p.add_argument('--frames',nargs='+',type=int,default=[])
    p.add_argument('--dir',type=Path,required=True)
    p.add_argument('--master',default='The-Life-of-a-Bee.mp4')
    p.add_argument('--exe',default='./honey')
    p.add_argument('--sound',type=Path)
    p.add_argument('--spp',type=int,default=0)
    p.add_argument('--samples',nargs=13,type=int,default=[64]*13)
    p.add_argument('--width',type=int,default=0)
    p.add_argument('--fps',type=int,choices=[1,2,3,4,5,6,10,12,15,20,30],default=5)
    p.add_argument('--crf',type=float,default=14)
    p.add_argument('--preset',default='slow')
    p.add_argument('--force',action='store_true')
    a=p.parse_args()
    d=a.dir
    d.mkdir(exist_ok=True,parents=True)
    if a.action=='animatic':
        ids=list(range(0,N,FPS//a.fps))
        w=a.width or 480
        expose(a,ids,w,w*9//16,a.spp or 4)
        verify(d,ids,w,w*9//16,False)
        encode(d,ids,a.fps,a.master,a.sound,18,'fast')
    elif a.action in ('proof','select'):
        ids=a.frames if a.action=='select' else [k for i in a.shots for k in MARKS[i]]
        if not ids:raise ValueError('No frames selected')
        w=a.width or 960
        expose(a,ids,w,w*9//16,a.spp or 12)
    elif a.action=='render':
        for i in a.shots:
            print(stamp(),'take',i,NAMES[i],flush=True)
            ids=list(range(EDGES[i],EDGES[i+1]))
            for attempt in range(2):
                try:
                    expose(a,ids,1920,1080,a.spp or a.samples[i])
                    break
                except sp.CalledProcessError:
                    if attempt:raise
            verify(d,ids,1920,1080,False)
    else:
        ids=list(range(N))
        verify(d,ids,1920,1080,a.action=='verify')
        if a.action=='encode':
            if not a.sound or not a.sound.is_file(): raise ValueError('The master requires a soundtrack')
            encode(d,ids,60,a.master,a.sound,a.crf,a.preset)
if __name__=='__main__':main()
