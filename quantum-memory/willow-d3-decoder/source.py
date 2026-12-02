"""Read a small group of original files from the fixed Zenodo ZIP."""
import io
from zipfile import ZipFile
SIZE=738541607
URL="https://zenodo.org/api/records/14238944/files/google_superdense_color_code_d3_d5.zip/content"
class Spans(io.RawIOBase):
    def __init__(self):
        self.spans=[];self.pos=0
    def seek(self,offset,whence=0):
        self.pos={0:0,1:self.pos,2:SIZE}[whence]+offset
        return self.pos
    def tell(self):
        return self.pos
    def seekable(self):
        return True
    def read(self,n=-1):
        if self.pos==SIZE:return b""
        for start,buf in self.spans:
            where=self.pos-start
            if 0<=where<len(buf):
                result=buf[where:] if n<0 else buf[where:where+n]
                self.pos+=len(result)
                return result
        raise ValueError(f"Missing ZIP range at {self.pos}")


def get(a,b):
    import requests
    import time
    for attempt in range(5):
        try:
            with requests.get(URL,params={"rangeid":f"{a}-{b}"},
                              headers={"Range":f"bytes={a}-{b-1}","Accept-Encoding":"identity"},
                              stream=True,timeout=(15,90)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {a}-{b-1}/{SIZE}"
                result=r.content
                assert len(result)==b-a
                return result
        except requests.RequestException:
            if attempt==4:raise
            time.sleep(2**attempt)
