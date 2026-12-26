"""Review a folder of exposures or the encoded film without re-rendering them."""
import argparse
import subprocess as sp
from pathlib import Path
import json
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from production import EDGES,NAMES,N

def sheet(items,path,width,columns):
    if not items:return
    height=width*9//16
    im=Image.new("RGB",(columns*(width+4)+4,((len(items)+columns-1)//columns)*(height+22)+4),(15,15,15))
    d=ImageDraw.Draw(im)
    try:font=ImageFont.truetype('DejaVuSansMono.ttf',12)
    except OSError:font=ImageFont.load_default()
    for j,(k,q) in enumerate(items):
        x=4+j%columns*(width+4)
        y=4+j//columns*(height+22)
        i=int(np.searchsorted(EDGES,k,side='right')-1)
        label=NAMES[i] if 0<=i<13 else 'test'
        im.paste(q.resize((width,height),Image.Resampling.LANCZOS),(x,y))
        d.text((x+2,y+height+2),f'{k:04d}    {k/60:06.2f} s    {label}',(185,185,185),font=font)
    path.parent.mkdir(exist_ok=True,parents=True)
    im.save(path,quality=94,subsampling=0)

def proof(a):
    names=sorted(a.src.glob('f_*.ppm'))
    if not names:raise ValueError('no PPM files in '+str(a.src))
    pairs=[]
    for p in names:
        i=int(p.stem[2:])
        if a.frames and i not in a.frames:continue
        q=Image.open(p)
        q.thumbnail((a.width,a.width*9//16),Image.Resampling.LANCZOS)
        pairs.append((i,q.copy()))
        if a.jpg:
            a.jpg.mkdir(parents=True,exist_ok=True)
            Image.open(p).save(a.jpg/(p.stem+'.jpg'),quality=97,subsampling=0)
    sheet(pairs[::a.skip],a.out,a.width,a.cols)

def film(a):
    # Analyse every decoded frame, but downsample for comparisons to reject Monte Carlo grain.
    data=json.loads(sp.check_output(['ffprobe','-v','error','-show_entries',
          'stream=codec_type,width,height,avg_frame_rate,duration,nb_frames,sample_rate,channels,codec_name,color_space,pix_fmt','-of','json',a.src]))
    print(data)
    v=next(x for x in data['streams'] if x['codec_type']=='video')
    rate=float(v['avg_frame_rate'].split('/')[0])/float(v['avg_frame_rate'].split('/')[1])
    if a.final:
        audio=next(x for x in data['streams'] if x['codec_type']=='audio')
        assert int(v['nb_frames'])==N and rate==60 and v['width']==1920 and v['height']==1080
        assert float(v['duration'])==78 and abs(float(audio['duration'])-78)<.024
        assert audio['sample_rate']=='48000' and audio['channels']==2
    w,h=320,180
    p=sp.Popen(['ffmpeg','-loglevel','error','-i',a.src,'-vf',f'scale={w}:{h}:flags=area',
                '-an','-f','rawvideo','-pix_fmt','rgb24','-'],stdout=sp.PIPE)
    rows=[]
    thumbs=[]
    prev=None
    num=0
    marks=set(a.frames or [x for k,l in zip(EDGES,EDGES[1:]) for x in (k,(k+l)//2,l-1)])
    marks={int(k*rate/60) for k in marks}
    for j in range(10000):
        buf=p.stdout.read(w*h*3)
        if not buf:break
        rgb=np.frombuffer(buf,dtype=np.uint8).reshape(h,w,3)
        k=round(60*j/rate)
        if j in marks:thumbs.append((k,Image.fromarray(rgb.copy())))
        lum=rgb[:,:,0]*np.float32(.2126)+rgb[:,:,1]*np.float32(.7152)+rgb[:,:,2]*np.float32(.0722)
        delta=np.mean(np.abs(lum-prev)) if prev is not None else 0
        sharp=(np.mean(np.abs(np.diff(lum,axis=0)))+np.mean(np.abs(np.diff(lum,axis=1))))/2
        rows.append([k,lum.mean(),lum.std(),(lum>248).mean(),(lum<6).mean(),delta,sharp])
        prev=lum
        num+=1
    assert p.wait()==0 and num==round(rate*78)
    vals=np.array(rows)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    np.savetxt(a.out.with_suffix('.csv'),vals,delimiter=',',fmt='%.5f',header='id,mean,std,bright,black,delta,sharp')
    for i,(k,l) in enumerate(zip(EDGES,EDGES[1:])):
        u=vals[(vals[:,0]>=k)&(vals[:,0]<l)]
        peak=u[1+np.argmax(u[1:,5])]
        print(f'{NAMES[i]:>8s}: Y {u[:,1].min():.0f}-{u[:,1].max():.0f} white {100*u[:,3].max():.1f}% black {100*u[:,4].max():.1f}% min detail {u[:,6].min():.1f} mean change {np.median(u[:,5]):.2f} peak {peak[5]:.1f} at {peak[0]:.0f}')
    sheet(thumbs,a.out,min(a.width,w),a.cols)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('src',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--width',type=int,default=384)
    p.add_argument('--jpg',type=Path)
    p.add_argument('--cols',type=int,default=3)
    p.add_argument('--frames',nargs='+',type=int)
    p.add_argument('--skip',type=int,default=1)
    p.add_argument('--final',action='store_true')
    a=p.parse_args()
    if a.src.is_dir():proof(a)
    else:film(a)
