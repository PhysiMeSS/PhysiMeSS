# This script attempts to download the windows mingw64 libraries which cannot be statically 
# included in the binary, and puts them in the root folder of PhysiCell
#
# Authors: Vincent Noel

import urllib.request
import os
import sys
import tarfile
from pathlib import Path
import tempfile
import zstandard  
import shutil

if zstandard is None:
            raise ImportError("pip install zstandard")

libs = {
    "https://repo.msys2.org/mingw/mingw64/mingw-w64-x86_64-gcc-libs-15.2.0-8-any.pkg.tar.zst": [
        "mingw64/bin/libgcc_s_seh-1.dll", "mingw64/bin/libgomp-1.dll"
    ],
    "https://repo.msys2.org/mingw/mingw64/mingw-w64-x86_64-libwinpthread-git-12.0.0.r747.g1a99f8514-1-any.pkg.tar.zst": [
        "mingw64/bin/libwinpthread-1.dll"
    ]
}

# Preferred: copy the libraries of the MSYS2 environment running this script, which are those of
# the compiler that builds the binary. Downloading fixed package versions breaks when MSYS2
# removes them from its repository.
dll_names = [f.split("/")[-1] for files in libs.values() for f in files]
search_dirs = [os.path.dirname(sys.executable)]
if os.environ.get("MINGW_PREFIX"):
    search_dirs.append(os.path.join(os.environ["MINGW_PREFIX"], "bin"))
local_dlls = {}
for name in dll_names:
    for directory in search_dirs:
        if os.path.isfile(os.path.join(directory, name)):
            local_dlls[name] = os.path.join(directory, name)
            break
if len(local_dlls) == len(dll_names):
    for name, path in local_dlls.items():
        print("Copying", path)
        shutil.copyfile(path, os.path.join(os.getcwd(), name))
    print('Done.\n')
    sys.exit(0)

for url, files in libs.items():

    fname = url.split("/")[-1]

    with tempfile.TemporaryDirectory() as temp_dir:

        def download_cb(blocknum, blocksize, totalsize):
            readsofar = blocknum * blocksize
            if totalsize > 0:
                percent = readsofar * 1e2 / totalsize
                s = "\r%5.1f%% %*d / %d" % (
                    percent, len(str(totalsize)), readsofar, totalsize)
                sys.stderr.write(s)
                if readsofar >= totalsize: # near the end
                    sys.stderr.write("\n")
            else: # total size is unknown
                sys.stderr.write("read %d\n" % (readsofar,))
        
        urllib.request.urlretrieve(url, os.path.join(temp_dir, fname), download_cb)
            
        
        archive = Path(os.path.join(temp_dir, fname))
        out_path = Path(temp_dir)

        dctx = zstandard.ZstdDecompressor()

        with tempfile.TemporaryFile(suffix=".tar") as ofh:
            with archive.open("rb") as ifh:
                dctx.copy_stream(ifh, ofh)
            ofh.seek(0)
            with tarfile.open(fileobj=ofh) as z:
                z.extractall(out_path)
    
        for file_path in files:
            shutil.copyfile(os.path.join(out_path, file_path), os.path.join(os.getcwd(), file_path.split("/")[-1]))

print('Done.\n')
