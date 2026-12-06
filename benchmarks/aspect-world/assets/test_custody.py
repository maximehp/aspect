"""Exercise only synthetic keys, bytes and freeze records."""
import tempfile,subprocess,sys
from custody import *
with tempfile.TemporaryDirectory() as t:
    root=Path(t); tag='1'*32; key=os.urandom(32); nonce=os.urandom(12); buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w') as z:z.writestr('fake','synthetic')
    b=buf.getvalue(); m=json.dumps(dict(id=tag,sha256=sha(b),salt='a'*64)).encode()
    c=nonce+AESGCM(key).encrypt(nonce,len(m).to_bytes(8,'big')+m+b,tag.encode())
    (root/(tag+'.key')).write_bytes(key); seal=root/(tag+'.seal'); seal.write_bytes(c)
    manifest=root/'manifest';manifest.write_text(json.dumps([dict(id=tag,commitment=sha(m),sealedSHA256=sha(c))]))
    freeze=root/'freeze';freeze.write_text('synthetic')
    cmd=[sys.executable,str(Path(__file__).with_name('custody.py')),root,'--manifest',manifest]
    def run(extra,success):
        q=subprocess.run(cmd+extra,capture_output=True)
        assert (q.returncode==0)==success
    run([],True);seal.write_bytes(c[:-1]);run([],False);seal.write_bytes(c)
    args=['--graduate',tag,'--freeze',freeze];run(args,True);run(args,False)
    assert (root/(tag+'.graduated')/'source.zip').read_bytes()==b
    print('synthetic verify, tamper rejection, graduation, export equality and duplicate rejection passed')
