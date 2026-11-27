#!/bin/bash
# DAS inventory for the 2024 TTALPto2Mu samples: EXONanoAOD -> parent -> children (MiniAOD?) and sites.
# Usage: bash das_inventory.sh > das_inventory.txt
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
NANO="RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1"
echo "### query: dataset=/TTALPto2Mu*/${NANO}/NANOAODSIM"
dasgoclient -query="dataset=/TTALPto2Mu*/${NANO}/NANOAODSIM" > nano_datasets.txt
wc -l < nano_datasets.txt
echo "### query: dataset=/TTALPto2Mu*/RunIII2024Summer24MiniAODv6*/MINIAODSIM"
dasgoclient -query="dataset=/TTALPto2Mu*/RunIII2024Summer24MiniAODv6*/MINIAODSIM"
echo "### query: dataset=/TTALPto2Mu*/RunIII2024Summer24*/MINIAODSIM (any campaign version)"
dasgoclient -query="dataset=/TTALPto2Mu*/RunIII2024Summer24*/MINIAODSIM"
echo "### query: dataset=/TTALPto2Mu*/*/MINIAODSIM (any campaign)"
dasgoclient -query="dataset=/TTALPto2Mu*/*/MINIAODSIM"
echo "### query: dataset=/TTALPto2Mu*/*/AODSIM"
dasgoclient -query="dataset=/TTALPto2Mu*/*/AODSIM"
echo "### query: dataset=/TTALPto2Mu*/*/NANOAODSIM (all nano variants)"
dasgoclient -query="dataset=/TTALPto2Mu*/*/NANOAODSIM" | sed 's#^/[^/]*/##' | sort | uniq -c
echo "### per EXONano dataset: parent, children of parent, and sites"
while read ds; do
  echo "== $ds"
  par=$(dasgoclient -query="parent dataset=$ds")
  echo "   parent: $par"
  for p in $par; do
    echo "   children of parent:"; dasgoclient -query="child dataset=$p" | sed 's/^/      /'
    echo "   parent site(s):"; dasgoclient -query="site dataset=$p" | sed 's/^/      /'
    echo "   parent summary:"; dasgoclient -query="summary dataset=$p" | sed 's/^/      /'
  done
  echo "   nano site(s):"; dasgoclient -query="site dataset=$ds" | sed 's/^/      /'
  echo "   nano summary:"; dasgoclient -query="summary dataset=$ds" | sed 's/^/      /'
done < nano_datasets.txt
