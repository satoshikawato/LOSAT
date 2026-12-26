# Publish only data produced by the trial scripts. Nothing from the environment.
from pathlib import Path
from io import BytesIO
import base64,zipfile,hashlib,sys
b=BytesIO()
with zipfile.ZipFile(b,"w",8) as z:
    for f in sorted(Path("results").glob("*")):
        if f.is_file() and f.suffix in (".csv",".json",".jsonl",".patch",".txt"):
            z.write(f,f.name)
data=b.getvalue()
print("ZIPCHECK",len(data),hashlib.sha256(data).hexdigest())
stream=base64.b64encode(data).decode()
for i in range(0,len(stream),3800): print("ZIPDATA",i,stream[i:i+3800])
