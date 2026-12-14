#! /bin/bash -x

# Arguments
MPIEXEC=${1}
BINDIR=${2}
PPNAME=${3}
INITNAME=${4}
BINNAME=${5}
POSTNAME=${6}
PPCONF=${7}
INITCONF=${8}
RUNCONF=${9}
POSTCONF=${10}
PROCS=${11}
PROCS_POST=${12}
eval DATPARAM=(`echo ${13} | tr -s '[' '"' | tr -s ']' '"'`)
eval DATDISTS=(`echo ${14} | tr -s '[' '"' | tr -s ']' '"'`)

PROCLIST=(`echo ${PROCS} | tr -s ',' ' '`)
TPROC=${PROCLIST[0]}
for n in ${PROCLIST[@]}
do
   (( n > TPROC )) && TPROC=${n}
done
PROCLIST_POST=(`echo ${PROCS_POST} | tr -s ',' ' '`)

#--- Settings for Aquarius (can be overridden by environment variables)
#  AQUARIUS_GROUP          : group name for "#PJM -g" (required)
#  AQUARIUS_RSCGRP         : resource group (default: debug-a)
#                            A job on one node with at most 4 GPUs and without MPS is moved to a GPU-shared group,
#                            which allocates only the requested GPUs ("#PJM -L gpu=N", N = 1, 2 or 4):
#                            debug-a, short-a -> share-short; regular-a -> share-N.
#                            A share* group can also be given directly.
#  AQUARIUS_USE_SHARE      : T/F, use the GPU-shared groups when possible (default: T)
#  AQUARIUS_ELAPSE         : elapsed time limit (default: 00:10:00)
#  AQUARIUS_PROCS_PER_NODE : max number of MPI processes per node (default: 8)
#  AQUARIUS_NGPU           : number of GPUs per node to be used (default: min(processes per node, 8))
#  AQUARIUS_USE_MPS        : T/F, use CUDA MPS (default: T if processes per node > AQUARIUS_NGPU)
#  AQUARIUS_MODULES        : modules to be loaded (default: "nvidia/24.11 nvmpi/24.11 cuda/12.2")
#  AQUARIUS_NETCDF_PREFIX  : if set, ${prefix}/netcdf/lib and ${prefix}/netcdf-fortran/lib are added to LD_LIBRARY_PATH
RSCGRP=${AQUARIUS_RSCGRP:-debug-a}
ELAPSE=${AQUARIUS_ELAPSE:-00:10:00}
PROCS_PER_NODE_MAX=${AQUARIUS_PROCS_PER_NODE:-8}
MODULES=${AQUARIUS_MODULES:-"nvidia/24.11 nvmpi/24.11 cuda/12.2"}

# Number of MPI processes to be allocated: the maximum among the main programs and the postprocesses
NPROC_ALLOC=${TPROC}
if [ ! ${POSTCONF} = "NONE" ]; then
   for n in ${PROCLIST_POST[@]}
   do
      (( n > NPROC_ALLOC )) && NPROC_ALLOC=${n}
   done
fi

NNODE=$(( (NPROC_ALLOC + PROCS_PER_NODE_MAX - 1) / PROCS_PER_NODE_MAX ))
NPERNODE=$(( (NPROC_ALLOC + NNODE - 1) / NNODE ))
if [ -n "${AQUARIUS_NGPU}" ]; then
   NGPU=${AQUARIUS_NGPU}
else
   NGPU=$(( NPERNODE < 8 ? NPERNODE : 8 ))
fi
if [ -n "${AQUARIUS_USE_MPS}" ]; then
   USE_MPS=${AQUARIUS_USE_MPS}
elif [ ${NPERNODE} -gt ${NGPU} ]; then
   USE_MPS=T
else
   USE_MPS=F
fi
GPU_LIST=$(seq -s, 0 $(( NGPU - 1 )))

# GPU-shared resource groups: only the requested GPUs are allocated (and visible as GPU 0..N-1).
# The number of GPUs requested must be 1, 2 or 4; with 3 GPUs, 4 are requested and 3 are used.
NGPU_REQ=$(( NGPU <= 2 ? NGPU : 4 ))
USE_SHARE=${AQUARIUS_USE_SHARE:-T}
if [ ${USE_SHARE} = "T" ] && [ ${NNODE} -eq 1 ] && [ ${NGPU} -le 4 ] && [ ${USE_MPS} = "F" ]; then
   case ${RSCGRP} in
      debug-a|short-a) RSCGRP=share-short ;;
      regular-a) RSCGRP=share-${NGPU_REQ} ;;
   esac
fi
case ${RSCGRP} in
   share*)
      if [ ${NNODE} -gt 1 ] || [ ${NGPU} -gt 4 ]; then
         echo "Error: the resource group ${RSCGRP} allows one node and at most 4 GPUs (NNODE=${NNODE}, GPUs=${NGPU})." >&2
         exit 1
      fi
      RSC_LINE="#PJM -L gpu=${NGPU_REQ}" ;;
   *)
      RSC_LINE="#PJM -L node=${NNODE}" ;;
esac
RANKS_PER_GPU=$(( (NPERNODE + NGPU - 1) / NGPU ))
if [ ${USE_MPS} = "T" ] && [ ${NNODE} -gt 1 ]; then
   echo "Error: CUDA MPS with multiple nodes is not supported (the MPS daemon would be started only on the first node)." >&2
   echo "       NNODE=${NNODE}, processes per node=${NPERNODE}, GPUs per node=${NGPU}." >&2
   echo "       Set AQUARIUS_NGPU (>= processes per node) or AQUARIUS_PROCS_PER_NODE so that MPS is not needed, or use one node." >&2
   exit 1
fi

# Processes are launched through ./select_gpu.sh, which selects the GPU used by OpenACC
# (NVCOMPILER_ACC_DEVICE_NUM) with the local rank of the MPI process.
# (${PJM_O_NODEINF} is expanded when run.sh is executed.)
MPIEXEC="mpiexec -machinefile \${PJM_O_NODEINF} -npernode ${NPERNODE} -n"
GPUBIND="./select_gpu.sh"

FILES_LLIO=""
if [ ! ${PPCONF} = "NONE" ]; then
   CONFLIST=(`echo ${PPCONF} | tr -s ',' ' '`)
   ndata=${#CONFLIST[@]}
   FILES_LLIO=`echo -e ${FILES_LLIO} ${BINDIR}/${PPNAME}`
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"
      RUN_PP=`echo -e "${RUN_PP}\n"${MPIEXEC} ${PROCLIST[i]} ${GPUBIND} ${BINDIR}/${PPNAME} ${CONFLIST[i]} "|| exit 1"`
      FILES_LLIO=`echo -e ${FILES_LLIO} ${CONFLIST[i]}`
   done
fi

if [ ! ${INITCONF} = "NONE" ]; then
   CONFLIST=(`echo ${INITCONF} | tr -s ',' ' '`)
   ndata=${#CONFLIST[@]}
   FILES_LLIO=`echo -e ${FILES_LLIO} ${BINDIR}/${INITNAME}`
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"
      RUN_INIT=`echo -e "${RUN_INIT}\n"${MPIEXEC} ${PROCLIST[i]} ${GPUBIND} ${BINDIR}/${INITNAME} ${CONFLIST[i]} "|| exit 1"`
      FILES_LLIO=`echo -e ${FILES_LLIO} ${CONFLIST[i]}`
   done
fi

if [ ! ${RUNCONF} = "NONE" ]; then
   CONFLIST=(`echo ${RUNCONF} | tr -s ',' ' '`)
   ndata=${#CONFLIST[@]}
   FILES_LLIO=`echo -e ${FILES_LLIO} ${BINDIR}/${BINNAME}`
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"
      RUN_MAIN=`echo -e "${RUN_MAIN}\n"${MPIEXEC} ${PROCLIST[i]} ${GPUBIND} ${BINDIR}/${BINNAME} ${CONFLIST[i]} "|| exit 1"`
      FILES_LLIO=`echo -e ${FILES_LLIO} ${CONFLIST[i]}`
   done
elif [ ! ${BINNAME} = "NONE" ]; then
   FILES_LLIO=`echo -e ${FILES_LLIO} ${BINDIR}/${BINNAME}`
   RUN_MAIN=`echo -e "${RUN_MAIN}\n"${MPIEXEC} ${TPROC} ${GPUBIND} ${BINDIR}/${BINNAME} "|| exit 1"`
fi

if [ ! ${POSTCONF} = "NONE" ]; then
   CONFLIST=(`echo ${POSTCONF} | tr -s ',' ' '`)
   ndata=${#CONFLIST[@]}
   FILES_LLIO=`echo -e ${FILES_LLIO} ${BINDIR}/${POSTNAME}`
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"
      RUN_POST=`echo -e "${RUN_POST}\n"${MPIEXEC} ${PROCLIST_POST[i]} ${GPUBIND} ${BINDIR}/${POSTNAME} ${CONFLIST[i]} "|| exit 1"`
      FILES_LLIO=`echo -e ${FILES_LLIO} ${CONFLIST[i]}`
   done
fi

array=( `echo ${TPROC} | tr -s 'x' ' '`)
x=${array[0]}
y=${array[1]:-1}
let xy="${x} * ${y}"


if [ -n "${AQUARIUS_NETCDF_PREFIX}" ]; then
   NETCDF_ENV="export LD_LIBRARY_PATH=${AQUARIUS_NETCDF_PREFIX}/netcdf-fortran/lib:${AQUARIUS_NETCDF_PREFIX}/netcdf/lib:\${LD_LIBRARY_PATH}"
else
   NETCDF_ENV=""
fi

if [ ${USE_MPS} = "T" ]; then
   MPS_START="
#--- CUDA MPS (several MPI processes share a GPU)
MPS_ID=\${PJM_JOBID:-\$\$}
export CUDA_MPS_PIPE_DIRECTORY=/tmp/nvidia-mps-\${USER}-\${MPS_ID}
export CUDA_MPS_LOG_DIRECTORY=/tmp/nvidia-mps-log-\${USER}-\${MPS_ID}
mkdir -p \${CUDA_MPS_PIPE_DIRECTORY} \${CUDA_MPS_LOG_DIRECTORY}
nvidia-cuda-mps-control -d
echo get_server_list | nvidia-cuda-mps-control"
   MPS_STOP="
#--- Stop CUDA MPS
echo quit | nvidia-cuda-mps-control
rm -rf \${CUDA_MPS_PIPE_DIRECTORY} \${CUDA_MPS_LOG_DIRECTORY}"
else
   MPS_START=""
   MPS_STOP=""
fi

cat << EOF1 > ./run.sh
#! /bin/bash -x
################################################################################
#
# ------ For Wisteria/BDEC-01 Aquarius
#  (${NPROC_ALLOC} MPI processes on ${NNODE} node(s): ${NPERNODE} processes and ${NGPU} GPU(s) per node, MPS=${USE_MPS})
#
################################################################################
#PJM -g ${AQUARIUS_GROUP}
#PJM -L rscgrp=${RSCGRP}
${RSC_LINE}
#PJM --mpi proc=${NPROC_ALLOC}
#PJM -L elapse=${ELAPSE}
#PJM -N scale-dg
#PJM -j
#PJM -s

export OMP_NUM_THREADS=1

${ADDITIONAL_CONF}

module purge
for m in ${MODULES}; do
  module load \${m}
done
${NETCDF_ENV}

ulimit -s unlimited

# GPUs used in this job
export CUDA_VISIBLE_DEVICES=${GPU_LIST}

# Wrapper to assign a GPU to each MPI process
# (CUDA_VISIBLE_DEVICES is kept, i.e. the same GPUs as the MPS daemon are visible, and the GPU used by OpenACC
#  is selected with NVCOMPILER_ACC_DEVICE_NUM. Consecutive local ranks share a GPU: ${RANKS_PER_GPU} rank(s) per GPU.)
cat << 'EOF_GPU' > ./select_gpu.sh
#! /bin/bash
LOCAL_RANK=\${OMPI_COMM_WORLD_LOCAL_RANK:-0}
GPU_ID=\$(( LOCAL_RANK / ${RANKS_PER_GPU} ))
export NVCOMPILER_ACC_DEVICE_NUM=\${GPU_ID}
echo "global rank=\${OMPI_COMM_WORLD_RANK} local rank=\${LOCAL_RANK} OpenACC GPU=\${GPU_ID}"
exec "\$@"
EOF_GPU
chmod +x ./select_gpu.sh
${MPS_START}

EOF1

# link to file or directory
ndata=${#DATPARAM[@]}

if [ ${ndata} -gt 0 ]; then
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"

      pair=(${DATPARAM[$i]})

      src=${pair[0]}
      dst=${pair[1]}
      if [ "${dst}" = "" ]; then
         dst=${pair[0]}
      fi

      if [ -f ${src} ]; then
         echo "ln -svf ${src} ./${dst}" >> ./run.sh
      elif [ -d ${src} ]; then
         echo "rm -f          ./${dst}" >> ./run.sh
         echo "ln -svf ${src} ./${dst}" >> ./run.sh
      else
         echo "datafile does not found! : ${src}"
         exit 1
      fi
   done
fi

# link to distributed file
ndata=${#DATDISTS[@]}

if [ ${ndata} -gt 0 ]; then
   for n in `seq 1 ${ndata}`
   do
      let i="n - 1"

      triple=(${DATDISTS[$i]})

      for np in `seq 1 ${triple[0]}`
      do
         let "ip = ${np} - 1"
         PE=`printf %06d ${ip}`

         src=${triple[1]}.pe${PE}.nc
         dst=${triple[2]}.pe${PE}.nc

         if [ -f ${src} ]; then
            echo "ln -svf ${src} ./${dst}" >> ./run.sh
         else
            echo "datafile does not found! : ${src}"
            exit 1
         fi
      done
   done
fi

cat << EOF2 >> ./run.sh

# run

${RUN_PP}
${RUN_INIT}
${RUN_MAIN}
${RUN_POST}
${MPS_STOP}

################################################################################
EOF2
