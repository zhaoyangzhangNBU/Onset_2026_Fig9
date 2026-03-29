OBJECTS 	= tissuespiralmain.cu
EXECUTABLE 	= 0.out
CC 			= nvcc
FLAGS = -std=c++11

Device_NUM  = 0
T_clamp		= 1.0
BEATS		= 20
REMOVEBEATS	= 20
t_trans		= 0.0

X_C			=100
C_R			=1024

MODPARAM	= ikfac
Para_opt	= 0.282
# 			  icalfac, itofac, inafac, ikifac, ikfac
#			  Paras for Scan
#			  0.09,    1.0,    23.0,   0.6047, 0.282
#			  Paras for Control

NCELLSX		= 1024
NCELLSY		= 1024
COMPRESSSIZEX=128
COMPRESSSIZEY=128

Distance   	= 250

t_out		= 5
stimulus	= -30.0
stimduration= 2.0
Voltage_C 	= -10.0
Voltage_off = -55.0

m_shift		= 0.0
h_shift		= 0.0
dshift		= 0.0

tauH_opt	= 1.0
tauD_opt	= 0.150
tauF_opt	= 1.0
tauX_opt	= 1.0

# Paras Set
G_Na_opt	= 23.0
G_si_opt	= 0.20
G_to_opt	= 5.0
G_K1_opt	= 0.6047
G_K_opt     = 1.0

default: all

all: LR1 

LR1:
	$(CC) $(FLAGS) $(OBJECTS) -o $(EXECUTABLE) -D LR1 -D Distance=${Distance} -D BEATS=${BEATS} -D REMOVEBEATS=${REMOVEBEATS} -D NCELLSX=${NCELLSX} -D NCELLSY=${NCELLSY} -D COMPRESSSIZEX=${COMPRESSSIZEX} -D COMPRESSSIZEY=${COMPRESSSIZEY} -D t_out=${t_out} -D stimulus=${stimulus} -D stimduration=${stimduration} -D Voltage_C=${Voltage_C} -D Voltage_off=${Voltage_off} -D T_clamp=${T_clamp} -D dshift=${dshift} -D m_shift=${m_shift} -D h_shift=${h_shift} -D tauH_opt=${tauH_opt} -D tauD_opt=${tauD_opt} -D tauF_opt=${tauF_opt} -D tauX_opt=${tauX_opt} -D G_Na_opt=${G_Na_opt} -D G_si_opt=${G_si_opt} -D G_to_opt=${G_to_opt} -D G_K1_opt=${G_K1_opt} -D G_K_opt=${G_K_opt} -D Device_NUM=${Device_NUM} -D t_trans=${t_trans} -D MODPARAM=${MODPARAM} -D Para_opt=${Para_opt} -D X_C=${X_C} -D C_R=${C_R}

clean:
	-rm -f *$(EXECUTABLE)

