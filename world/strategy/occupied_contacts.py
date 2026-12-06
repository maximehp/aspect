"""Tiny Kitchen edge regression set. Ray words are the actual Metal float32 inputs."""
import sys
sys.dont_write_bytecode=True
from occupied import np,domain_scene,run,contact,scratch

# Pose, (reader, light, site, domain, shape, dark), (origin, direction, limit)
contacts=[
    (0,[0, 0, 36, 27501, 2, 1],[1064850897, 3165109577, 3196298063, 3202724563, 1047931294, 3210501142, 1073236722]),
    (0,[0, 0, 43, 30584, 2, 1],[1062498606, 3165109577, 1038083670, 3197097530, 1046861636, 3211714669, 1074706096]),
    (0,[0, 0, 56, 31061, 2, 1],[1062394772, 3165109577, 1040809292, 3196653419, 1046495686, 3211801448, 1074883156]),
    (6,[3, 1, 48, 39155, 0, 1],[3197460972, 1078889089, 3221899834, 1058769734, 3201789246, 1059877851, 1079610634]),
    (6,[0, 1, 58, 13123, 0, 1],[1062746534, 1055456238, 3211390630, 1055789230, 1060347236, 1057634623, 1072992303]),
    (6,[0, 0, 53, 14578, 0, 1],[1056998590, 1038215289, 3223104135, 3200410797, 1058579747, 1060442956, 1057487231]),
]
def main(d):
    domain_scene.prepare(d)
    for i,t,r in contacts:contact(d,i,'contact '+' '.join(map(str,t+r)),True)
if __name__=='__main__':sys.exit(scratch.managed(main))
