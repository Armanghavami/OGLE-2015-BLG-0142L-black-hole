import numpy as np, post, json, sys
from PIL import Image
def comp(src, out, black=20, soft=150, white=2e4, sat=1.25, core=0.7, halo=0.03, halo_scale=8, whiten=1.0, scale=1):
    I=np.load(src).astype(np.float64)
    if scale>1:
        H,W,_=I.shape; I=I[:H//scale*scale,:W//scale*scale].reshape(H//scale,scale,W//scale,scale,3).mean((1,3))
    G=post.psf_conv(I, core=core, halo_frac=halo, halo_scale=halo_scale)
    o=post.tonemap(G, black, soft, white, sat=sat, whiten=whiten)
    Image.fromarray((o*255+0.5).astype(np.uint8)).save(out)
if __name__=='__main__':
    vs=json.loads(sys.argv[2]); ims=[]
    for i,v in enumerate(vs):
        comp(sys.argv[1], f'_b{i}.png', **v); ims.append(Image.open(f'_b{i}.png').resize((640,360), Image.LANCZOS))
    S=Image.new('RGB',(1280,360*((len(ims)+1)//2)))
    for i,im in enumerate(ims): S.paste(im,((i%2)*640,(i//2)*360))
    S.save('tune_bh.png')
