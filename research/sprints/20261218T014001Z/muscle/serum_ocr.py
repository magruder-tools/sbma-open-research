"""Optional Tesseract source check of printed correlations only, no measurement extraction."""
import io,sys,subprocess,re,os
from pathlib import Path
from zipfile import ZipFile
import pandas as pd
from PIL import Image,ImageOps
from acquire import get

def ocr(img,mode,scale=1):
 a=io.BytesIO()
 if scale>1:img=img.resize((img.width*scale,img.height*scale))
 ImageOps.expand(img.convert('L'),border=15,fill=255).save(a,format='PNG')
 p=subprocess.run(['tesseract','stdin','stdout','--psm',str(mode)],input=a.getvalue(),
        check=True,capture_output=True,env={**os.environ,'OMP_THREAD_LIMIT':'1'})
 return p.stdout.decode('utf-8').strip().replace('−','-')
def main(folder):
 fig=Image.open(get('hij_fig1',folder))
 line=ocr(fig.crop((241,257,340,275)),6,5)
 assert re.search(r'0\.424,\s*p\s*<\s*0\.001',line)
 src=pd.read_csv(Path(__file__).resolve().parent/'serum_pairs.csv')
 print('Figure 1A checked')
 with ZipFile(get('hijikata',folder)) as z:
  for j in [1,2]:
   original=Image.open(io.BytesIO(z.read(f'word/media/image{j}.png')))
   matches=[]
   for top in ([118,558] if j==1 else [117]):
    # Restrict to the printed equation strip, excluding plotted data.
    txt=ocr(original.crop((0,top,original.width,top+43)),6,2)
    matches.extend([float(v) for v in re.findall(r'(-?0\.\d{3}),',txt)])
    print('Read',txt)
   target=src[src.source.eq('FigS'+str(j))].r.to_list()
   assert matches==target,(matches,target)
   print('Figure S'+str(j),'checked',len(target),'correlations')
if __name__=='__main__':main(Path(sys.argv[1]))
