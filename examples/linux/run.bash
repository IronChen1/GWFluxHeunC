# All four examples send data to stdout and diagnostics to stderr.
exe=${GWFLUX_EXE:-"$root/build/gwflux"}
if [[ ! -x "$exe" ]]; then
    echo "Build build/gwflux from the project root first." >&2
    exit 1
fi
if [[ "$task" != mode && "$s" != -2 ]]; then
    echo "The scalar field supports only mode and list." >&2
    exit 1
fi
mkdir -p -- "$root/results"
name=$(basename -- "$0" .sh)
ext=json
if [[ "$task" == mode ]]; then ext=csv; fi
tmp=$(mktemp "$root/results/.gwflux.XXXXXXXX")
trap 'rm -f -- "$tmp"' EXIT
code=0
"$exe" "${base[@]}" "$task" "${orbit[@]}" "${args[@]}" "${flags[@]}" >"$tmp" || code=$?
if (( code != 0 && code != 2 )); then exit "$code"; fi
if [[ ! -s "$tmp" ]]; then echo "The solver returned no data." >&2; exit 1; fi
out="$root/results/${name}_s${s}_${task}_$(date +%Y%m%d_%H%M%S)_${tmp##*.}.$ext"
mv -- "$tmp" "$out"
trap - EXIT
cat -- "$out"
echo "Saved $out" >&2
if (( code == 2 )); then echo "Some convergence checks failed." >&2; fi
exit "$code"
