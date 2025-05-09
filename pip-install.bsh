#!/bin/bash
IDIR="$1"
if [[ "${IDIR}" != "" ]] && [[ -d "${IDIR}" ]]; then
  PIPV="$(pip --version | grep python3 )"
  PIP3="pip"
  if [[ -z ${PIPV} ]]; then
    PIPV="$(pip3 --version | grep python3 )"
    PIP3="pip3"
  fi
  if [[ "${PIPV}" != "" ]]; then
    # AB: we don't need to check for and remove an existing installation since pip does it!
    #
    #PYTHON3="$(find $HOME/.local/lib/ -mindepth 1 -maxdepth 1 -type d -name python3*)"
    #SHAPES="$(find ${PYTHON3}/site-packages -mindepth 1 -maxdepth 1 -type d -name Shapespyer*)"
    #if [[ ! -z ${SHAPES} ]]; then
    #  echo "Removing previous installation:"
    #  echo "rm -rfv  ${SHAPES}"
    #  rm -rfv  ${SHAPES}
    #fi
    echo "Installing Shapespyer package found in '$1'"
    $PIP3 install ${IDIR}
    
    if [ $? -eq 0 ] && [ "$(echo $PATH | grep 'shapespyer/scripts')" == "" ]; then
      export PATH="$PATH:${IDIR}/scripts"
    fi
  else
    echo "No pip nor pip3 command found - FULL STOP!"
  fi
  
else
  echo "Directory '$1' not found - FULL STOP!"
fi

