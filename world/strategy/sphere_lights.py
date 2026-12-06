"""Make Blender's actual finite POINT geometry explicit without changing flux.

Blender 4.5.2 defaults use_soft_falloff=True, which maps to a receiver-facing
disk. False selects the sphere. Keep normalize=True and 4*pi*I watts. Call
after building the application's reference script, before writing it.
"""
def explicit(script, *, disk=False):
    anchor="l.location=source['position']"
    if script.count(anchor)!=1 or 'use_soft_falloff' in script:
        raise ValueError('Review finite lamp binding before patching')
    # Preserve a one-line loop as well as the common indented suite. Use a
    # runtime check even when Python assertions have been disabled.
    setting='l.data.use_soft_falloff='+repr(bool(disk))+';l.data.normalize=True;'
    check=('(l.data.type=="POINT" and l.data.use_soft_falloff=='+repr(bool(disk))+
           ' and l.data.normalize and l.data.exposure==0 and not l.data.use_temperature and not l.data.use_nodes) or (_ for _ in ()).throw(RuntimeError("finite lamp contract"));')
    return script.replace(anchor,setting+check+anchor)
