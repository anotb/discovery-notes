# /// script
# requires-python = "==3.12.*"
# dependencies = ["invrs-gym==1.6.2", "fmmax==1.7.1", "imageruler==0.3.0",
#   "jax==0.12.1", "jaxlib==0.12.1", "totypes==0.9.1", "numpy==2.5.5",
#   "scipy==1.18.1", "refractiveindex2==0.1.1", "threadpoolctl==3.8.0"]
# ///
"""Save the parent design's outgoing fields at 2 micrometres for the tolerance replay."""
import argparse
import dataclasses
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify import BANDS, bayer, jax, jnp, np, read_design, threadpool_limits
from invrs_gym.challenges.bayer import component
from invrs_gym.utils import materials


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder",type=Path)
    args=ap.parse_args()
    args.folder.mkdir(parents=True,exist_ok=True)
    jax.config.update("jax_enable_x64",True)
    jax.config.update("jax_platform_name","cpu")
    p,_=read_design("parent")
    p["offset_monitor_substrate"]=dataclasses.replace(p["offset_monitor_substrate"],array=jnp.asarray(2.))
    challenge=bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS,approximate_num_terms=1000))
    @jax.jit
    def solve(params,w):
        response,aux=challenge.component.response(params,wavelength=w)
        ex,ey,_=aux[component.EFIELD_XY]
        hx,hy,_=aux[component.HFIELD_XY]
        n=jnp.sqrt(materials.permittivity(challenge.component.spec.material_substrate,w))
        return ex,ey,hx,hy,response.transmission,n
    with threadpool_limits(limits=3):
        for w in BANDS:
            ex,ey,hx,hy,t,n=map(np.asarray,solve(p,jnp.asarray([w])))
            path=args.folder/f"fields-1000-2.0-0-0-{w}.npz"
            np.savez_compressed(path,ex=ex[0],ey=ey[0],hx=hx[0],hy=hy[0],transmission=t[0],n=n[0])
            print(path.name,flush=True)


if __name__=="__main__":
    main()
