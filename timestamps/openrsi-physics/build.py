"""Build the three PC distributions from the signed release commit in the repository root."""
from pathlib import Path as P
import hashlib,zipfile,io,json
def h(b):return hashlib.sha256(b).hexdigest()
def sums(d):return ''.join(h(d[k])+'  '+k+'\n' for k in sorted(d)).encode()
def buildpc(n,m,out):
 tag='pc-'+n+'-v1'
 dest=out/tag
 dest.mkdir(exist_ok=True,parents=True)
 pdf=P('docs/downloads/pc'+n+'.pdf').read_bytes()
 ts=P('timestamps/openrsi-physics')
 root=P('OpenRSI-Physics/physics-commons-pc'+n)
 proof=ts/(m['ID']+'v1.1.pdf.ots')
 assert pdf==(root/f'aixiv/v1.1/PC-{n}.pdf').read_bytes() and h(pdf)==m['p2']
 assert proof.read_bytes()[33:65]==hashlib.sha256(pdf).digest()
 with zipfile.ZipFile('docs/downloads/pc'+n+'.zip') as z:
  assert not z.testzip()
  fs={p:z.read(p) for p in z.namelist()}
  assert fs.pop('SHA256SUMS')==sums(fs)
  assert fs[f'PC-{n}.pdf']==pdf and h(fs[f'PC-{n}.tex'])==m['t2']
  assert fs[proof.name]==proof.read_bytes() and all('..' not in k and not k.startswith('/') for k in fs)
 fs['initial/PC-'+n+'.tex']=(root/f'aixiv/v1.0/PC-{n}.tex').read_bytes()
 old=m['ID']+'v1.0.pdf.ots'
 fs['initial/'+old]=(ts/old).read_bytes()
 assert fs['initial/'+old][33:65].hex()==m['pdf_sha256']
 urls=['https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc'+n+'/index.html',m['abs'],m['abs']+'v1.0',m['abs']+'v1.1']
 rec={'tag':tag,'title':m['title'],'paper':f'PC-{n}.pdf','sha256':m['p2'],'pdf_receipt':proof.name,'initial_pdf_sha256':m['pdf_sha256'],'original_materials':m['github'],'commons':m['issue'],'collection_doi':m['commons_doi'],'public_pages':[{'url':u,'captures':snapshots.get(u,[])} for u in urls]}
 fs['PUBLICATION.json']=(json.dumps(rec,indent=2)+'\n').encode()
 fs['guide.md']=(root/'aixiv/v1.1/guide.md').read_bytes()
 if n=='90983':fs['checks/moments.py']=(root/'aixiv/v1.1/moments.py').read_bytes()
 inside=sums(fs)
 fs['SHA256SUMS']=inside
 buf=io.BytesIO()
 with zipfile.ZipFile(buf,'w') as z:
  for k,v in sorted(fs.items()):
   i=zipfile.ZipInfo(k,(1980,1,1,0,0,0))
   i.create_system=3
   i.external_attr=0o100644<<16
   z.writestr(i,v)
 with zipfile.ZipFile(buf) as z:assert not z.testzip() and all(z.read(k)==v for k,v in fs.items())
 assets={tag+'.pdf':pdf,tag+'.pdf.ots':proof.read_bytes(),tag+'.zip':buf.getvalue(),tag+'-files.sha256':inside}
 assets[tag+'-assets.sha256']=sums(assets)
 for k,v in assets.items():(dest/k).write_bytes(v)
 return tag,assets

data={'90967': {'title': 'No return of pair entanglement in ideal Dicke superradiance', 'issue': 'https://github.com/OpenRSI-Foundation/physics-commons/issues/9449', 'github': 'https://github.com/gawakkyu0603-bit/physics/tree/e73e91882939ff3853360d01d23ac2f86db263ab/OpenRSI-Physics/physics-commons-pc90967', 'sha': 'e73e91882939ff3853360d01d23ac2f86db263ab', 'ID': 'aixiv.261227.000001', 'abs': 'https://aixiv.science/abs/aixiv.261227.000001', 'url': 'https://aixiv.science/abs/aixiv.261227.000001v1.0', 'version': 'v1.0', 'pdf_sha256': '6f53ffaf6d457610a40608ae95ce487303afb735877eb149d8d319651288eeef', 'tex_sha256': '187efa9910e252967675289bb208416236d157791b5527072cb42413b9117099', 'pages': 9, 'source_commit': 'b57932072449feb23c026fc6f49f751b9de802b3', 'commons_doi': '10.5281/zenodo.25305117', 'p2': '767bb625812baad51fdc3ffd25698cf0565c1bf4915cc1c50da3efa55d7d1fe1', 't2': '45ed12d19aaa5090ab205ee5dd3078014ad004d5f16a5570470b38e9e1d24421', 'np': 10}, '90983': {'title': 'The fastest matched photon is optimal under opposite frequency drift', 'issue': 'https://github.com/OpenRSI-Foundation/physics-commons/issues/9541', 'github': 'https://github.com/gawakkyu0603-bit/physics/tree/7e599228377b64a89ed4a5aa4aa6a9a74480b092/OpenRSI-Physics/physics-commons-pc90983', 'sha': '7e599228377b64a89ed4a5aa4aa6a9a74480b092', 'ID': 'aixiv.261227.000002', 'abs': 'https://aixiv.science/abs/aixiv.261227.000002', 'url': 'https://aixiv.science/abs/aixiv.261227.000002v1.0', 'version': 'v1.0', 'pdf_sha256': '731bd854ce6cd21897eb3e63c0c269e099c0fd070e05486ca194f67523850dd7', 'tex_sha256': 'd4954f385df55650dd71db573e20950035aaac888c3d6b2133b5f719b55d6f3b', 'pages': 8, 'source_commit': 'b57932072449feb23c026fc6f49f751b9de802b3', 'commons_doi': '10.5281/zenodo.25305117', 'p2': '151259e926eaa0784b72789b2606c1caabd555fb67a2b7b7307d5e19731d67b7', 't2': '1cbae141b2d527487b2d132f3e946c79bc91703d6ccd7dc877137972d6a25a41', 'np': 9}, '90984': {'title': 'A fixed dimension prefactor for five-level catalytic work extraction', 'issue': 'https://github.com/OpenRSI-Foundation/physics-commons/issues/9542', 'github': 'https://github.com/gawakkyu0603-bit/physics/tree/7e599228377b64a89ed4a5aa4aa6a9a74480b092/OpenRSI-Physics/physics-commons-pc90984', 'sha': '7e599228377b64a89ed4a5aa4aa6a9a74480b092', 'ID': 'aixiv.261227.000003', 'abs': 'https://aixiv.science/abs/aixiv.261227.000003', 'url': 'https://aixiv.science/abs/aixiv.261227.000003v1.0', 'version': 'v1.0', 'pdf_sha256': 'b00cc2469fb60f61f090acbcebda345f5006af71de455a4b63797fae0b94a129', 'tex_sha256': '2b2f096fc4e7cba6acffefc357b02c62f97f4d5d054fa7310fd92137fa71f512', 'pages': 7, 'source_commit': 'b57932072449feb23c026fc6f49f751b9de802b3', 'commons_doi': '10.5281/zenodo.25305117', 'p2': 'da94af2525c34e4be5fb76bb325dd06fcb47d30d17eb23597371dfe70b9177fa', 't2': '3ea84e67ab53cc97a4fcca4a45a217102bc4624cca001f92af8afd768f3af410', 'np': 8}}
snapshots={'https://aixiv.science/abs/aixiv.261227.000001v1.0': ['https://web.archive.org/web/20261227082600/https://aixiv.science/abs/aixiv.261227.000001v1.0'], 'https://aixiv.science/abs/aixiv.261227.000002v1.0': ['https://web.archive.org/web/20261227082629/https://aixiv.science/abs/aixiv.261227.000002v1.0'], 'https://aixiv.science/abs/aixiv.261227.000003v1.0': ['https://web.archive.org/web/20261227082654/https://aixiv.science/abs/aixiv.261227.000003v1.0'], 'https://aixiv.science/abs/aixiv.261227.000001': ['https://web.archive.org/web/20261227082715/https://aixiv.science/abs/aixiv.261227.000001'], 'https://aixiv.science/abs/aixiv.261227.000002': ['https://web.archive.org/web/20261227082738/https://aixiv.science/abs/aixiv.261227.000002'], 'https://aixiv.science/abs/aixiv.261227.000003': ['https://web.archive.org/web/20261227082804/https://aixiv.science/abs/aixiv.261227.000003'], 'https://aixiv.science/abs/aixiv.261227.000001v1.1': ['https://web.archive.org/web/20261227084310/https://aixiv.science/abs/aixiv.261227.000001v1.1'], 'https://aixiv.science/abs/aixiv.261227.000002v1.1': ['https://web.archive.org/web/20261227084337/https://aixiv.science/abs/aixiv.261227.000002v1.1'], 'https://aixiv.science/abs/aixiv.261227.000003v1.1': ['https://web.archive.org/web/20261227084404/https://aixiv.science/abs/aixiv.261227.000003v1.1'], 'https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90967/index.html': ['https://web.archive.org/web/20261227085458/https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90967/index.html'], 'https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90983/index.html': ['https://web.archive.org/web/20261227085554/https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90983/index.html'], 'https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90984/index.html': ['https://web.archive.org/web/20261227085611/https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90984/index.html']}

def batch(out):
 for n,m in data.items():
  tag,files=buildpc(n,m,out)
  src=P('timestamps/releases')/tag
  for suffix in ['-files.sha256','-assets.sha256']:
   assert files[tag+suffix]==(src/(tag+suffix)).read_bytes()
  name=tag+'-assets.sha256.ots'
  proof=(src/name).read_bytes()
  assert proof[33:65].hex()==h(files[tag+'-assets.sha256'])
  (out/tag/name).write_bytes(proof)
  assert len(list((out/tag).iterdir()))==6
  print('BATCH',tag,h(files[tag+'-assets.sha256']),flush=True)
if __name__=='__main__':
 import sys
 if not __debug__: raise RuntimeError('Run with assertions enabled')
 batch(P(sys.argv[1]))
