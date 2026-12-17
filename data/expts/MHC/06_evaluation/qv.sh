#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
if [[ $# -eq 0 ]]; then set -- all; fi
arguments=("$@")
input_override=
action=
for ((i=0; i<${#arguments[@]}; i++)); do
  case ${arguments[i]} in
    --work) export WORK="${arguments[i+1]:?--work requires a directory}"; ((i+=1)) ;;
    --work=*) export WORK="${arguments[i]#--work=}" ;;
    --input) input_override="${arguments[i+1]:?--input requires a file}"; ((i+=1)) ;;
    --input=*) input_override="${arguments[i]#--input=}" ;;
    all|prepare|score|collect) action=${arguments[i]} ;;
    --output-dir|--export|--truth-maternal|--truth-paternal|--kmc|--kmc-tools|--threads|--memory-gb) ((i+=1)) ;;
  esac
done
if [[ "$action" == all || "$action" == prepare ]]; then
  if [[ -z "$input_override" ]]; then "$PYTHON" "$here/collect.py"; fi
  "$PYTHON" "$here/verify.py" --input "${input_override:-$WORK/results/benchmark.json}"
fi
"$PYTHON" "$here/qv.py" "$@"
