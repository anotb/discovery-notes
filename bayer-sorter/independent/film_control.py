"""Independent Sellmeier / Airy film transmission versus the Bayer challenge's forward fields."""
import cmath
import dataclasses
import json
import math
import os
from pathlib import Path
import time

os.environ.update(JAX_PLATFORMS="cpu", JAX_ENABLE_X64="true", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
import jax
jax.config.update("jax_enable_x64",True)
from jax import numpy as jnp
import numpy as np
from invrs_gym.challenges.bayer import challenge as bayer, component
from totypes import json_utils
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
W=np.array([.433,.467,.533,.567,.633,.667])


def n_sellmeier(path,wl):
    values=next(line.split(":",1)[1] for line in path.read_text().splitlines() if "coefficients:" in line)
    constant,*pairs=map(float, values.split())
    return math.sqrt(1+constant+sum(B*wl**2/(wl**2-C*C) for B,C in zip(pairs[::2],pairs[1::2])))


def air_film_silica(wavelength,h,solid):
    n0=1.
    n1=n_sellmeier(HERE/"Luke.yml",wavelength) if solid else 1.
    ns=n_sellmeier(HERE/"Malitson.yml",wavelength)
    r01=(n0-n1)/(n0+n1);r12=(n1-ns)/(n1+ns)
    phase=cmath.exp(1j*2*math.pi*n1*h/wavelength)
    amp=(2*n0/(n0+n1))*(2*n1/(n1+ns))*phase/(1+r01*r12*phase**2)
    return ns*abs(amp)**2,ns


def main():
    f=HERE.parent/"parent.json"
    if not f.is_file():
        f=HERE/"inputs"/"parent.json"
    original=json_utils.pytree_from_json(f.read_text())
    original=jax.tree.map(lambda x:jnp.asarray(x,dtype=jnp.float64),original)
    params=dict(original)
    h=.6
    params["thickness_metasurface"]=dataclasses.replace(params["thickness_metasurface"],array=jnp.asarray(h))
    # The constant mask cannot scatter into nonzero orders. A small basis is exact for this control.
    challenge=bayer.bayer_sorter(sim_params=dataclasses.replace(bayer.BAYER_SIM_PARAMS, approximate_num_terms=9))
    @jax.jit
    def forward(p,w):
        response,aux=challenge.component.response(p,wavelength=w)
        tangential=tuple(x[0,0] for x in (*aux[component.EFIELD_XY][:2],*aux[component.HFIELD_XY][:2]))
        return response.transmission, tangential
    rows=[]
    started=time.perf_counter()
    with threadpool_limits(limits=1):
        for solid in (0,1):
            density=params["density_metasurface"]
            params["density_metasurface"]=dataclasses.replace(density,array=jnp.full_like(density.array,solid))
            for w in W:
                trans,ns=air_film_silica(w,h,solid)
                results=[]
                for z in (2.0,2.5):
                    params["offset_monitor_substrate"]=dataclasses.replace(params["offset_monitor_substrate"],array=jnp.asarray(z))
                    quadrants,fields=forward(params,jnp.asarray(w))
                    results.append((np.array(quadrants),np.array(fields)))
                predicted=cmath.exp(1j*2*math.pi*ns*.5/w)
                phase_error=np.max(np.abs(results[1][1]-predicted*results[0][1]))/np.max(np.abs(results[0][1]))
                err=max(np.max(abs(q-trans/4)) for q,_ in results)
                rows.append(dict(solid=solid,wavelength_um=w,analytic_total_T=trans,official_quadrants=results[0][0].tolist(),
                                 max_quadrant_error=float(err),max_relative_field_propagation_error=float(phase_error)))
    out=dict(wavelengths=W.tolist(),terms=9,film_thickness_um=h,offsets_um=[2.,2.5],cpu_seconds_wall=time.perf_counter()-started,
             max_power_error=max(r["max_quadrant_error"] for r in rows),
             max_relative_field_propagation_error=max(r["max_relative_field_propagation_error"] for r in rows),rows=rows)
    (HERE/"film-results.json").write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k!="rows"})
    assert out["max_power_error"]<2e-10 and out["max_relative_field_propagation_error"]<2e-10


if __name__=="__main__":main()
