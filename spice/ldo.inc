.model nm nmos (level=1 vto=0.45 kp=300u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n)
.model pm pmos (level=1 vto=-0.45 kp=60u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n)
.param esr=0.3
M1 x    fbx  tail 0   nm W=10u   L=0.5u
M2 gate ref  tail 0   nm W=10u   L=0.5u
M3 x    x    vin  vin pm W=10u   L=0.5u
M4 gate x    vin  vin pm W=10u   L=0.5u
M5 tail bias 0    0   nm W=8u    L=0.5u
M8 bias bias 0    0   nm W=2u    L=0.5u
MP out  gate vin  vin pm W=1200u L=0.2u
Iref vin bias 10u
R1 out fb 30k
R2 fb 0 120k
Cout out c 1u
Resr c 0 {esr}
Vref ref 0 1.2
