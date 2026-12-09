"""从原书 PDF 取出内嵌的位图（页边小图），裁去白边，存成 figures/orig/ 下的 PDF。在卷目录下运行：
python3 code/S11_origfig.py <PDF页> <该页第几张图,从0起> <输出名.pdf>"""
import sys, io, glob, fitz
from PIL import Image, ImageChops
p, k, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
d = fitz.open(glob.glob('../../教材/Hernan-Robins_2026-08*.pdf')[0])
im = Image.open(io.BytesIO(d.extract_image(d[p-1].get_images()[k][0])['image'])).convert('L')
im = im.point(lambda v: 255 if v > 235 else v)
bb = ImageChops.invert(im).getbbox()
im = im.crop((bb[0]-10, bb[1]-10, bb[2]+10, bb[3]+10))
im.save('figures/orig/' + out, resolution=400); print(out, im.size)
