"""Offline custodian only. Never run against the live reserve from a developer session."""
import argparse,hashlib,io,json,os,re,zipfile,datetime
from pathlib import Path
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
sha=lambda b:hashlib.sha256(b).hexdigest()
def check(ok):
    if not ok: raise ValueError('custody verification failed')
def unpack(root,row):
    tag=row['id']; check(re.fullmatch('[0-9a-f]{32}',tag))
    c=(root/(tag+'.seal')).read_bytes(); check(sha(c)==row['sealedSHA256'])
    p=AESGCM((root/(tag+'.key')).read_bytes()).decrypt(c[:12],c[12:],tag.encode())
    n=int.from_bytes(p[:8],'big'); m=p[8:8+n]; b=p[8+n:]
    check(sha(m)==row['commitment']); meta=json.loads(m)
    check(meta['id']==tag and sha(b)==meta['sha256'] and len(meta['salt'])==64)
    with zipfile.ZipFile(io.BytesIO(b)) as z: check(z.testzip() is None)
    return m,b
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path); a.add_argument('--manifest',type=Path,default=Path(__file__).with_name('reserve.json'))
    a.add_argument('--graduate',metavar='ID'); a.add_argument('--freeze',type=Path)
    args=a.parse_args(); root=args.root; os.umask(0o077)
    rows=json.loads(args.manifest.read_text()); check(len({r['id'] for r in rows})==len(rows))
    if not args.graduate:
        seen=set()
        for row in rows:
            tag=row['id']; m,b=unpack(root,row); check(sha(b) not in seen); seen.add(sha(b))
            print(tag,'verified','spent' if (root/(tag+'.spent')).exists() else 'sealed')
        return
    check(args.freeze is not None and args.freeze.stat().st_size>0)
    row=next(r for r in rows if r['id']==args.graduate); tag=row['id']; m,b=unpack(root,row)
    freeze=args.freeze.read_bytes()
    # Exclusive durable retirement precedes any plaintext export. A failed export stays spent.
    with (root/(tag+'.spent')).open('x') as f:
        json.dump(dict(id=tag,freezeSHA256=sha(freeze),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),f)
        f.flush(); os.fsync(f.fileno())
    fd=os.open(root,os.O_RDONLY)
    try: os.fsync(fd)
    finally: os.close(fd)
    dst=root/(tag+'.graduated'); dst.mkdir()
    for name,data in [('freeze',freeze),('manifest.json',m),('source.zip',b)]: (dst/name).write_bytes(data)
    print(tag,'spent')
if __name__=='__main__': main()
