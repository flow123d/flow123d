#!/bin/bash
set -eu

repo_dir="$(cd "$(dirname "$0")/../.." && pwd)"
fixture="$(mktemp -d)"
trap 'rm -rf "$fixture"' EXIT
mkdir -p "$fixture/tests/cases" "$fixture/bin"
cp "$repo_dir/tests/runpytest" "$fixture/tests/runpytest"

cat > "$fixture/bin/python" <<'EOF'
#!/bin/bash
if [ "$1" = - ]; then
    printf '%s\0' "$2/example.py" "$2/second.py"
elif [ "$1" = -m ]; then
    printf 'compare %s\n' "${*: -1}" >> "$TEST_LOG"
else
    printf 'script %s\n' "$*" >> "$TEST_LOG"
fi
EOF
cat > "$fixture/bin/mpiexec" <<'EOF'
#!/bin/bash
printf 'mpi %s %s\n' "$1" "$2" >> "$TEST_LOG"
cat > /dev/null
shift 2
exec "$@"
EOF
chmod +x "$fixture/bin/python" "$fixture/bin/mpiexec"
export TEST_LOG="$fixture/log"

bash "$fixture/tests/runpytest" "$fixture/tests/cases/example.py" 'argument with spaces'
printf 'mpi -np 1\nscript %s argument with spaces\n' "$fixture/tests/cases/example.py" > "$fixture/expected"
diff -u "$fixture/expected" "$TEST_LOG"

: > "$TEST_LOG"
bash "$fixture/tests/runpytest" "$fixture/tests/cases" 'argument with spaces'
printf 'compare --prepare\nmpi -np 1\nscript %s argument with spaces\ncompare %s\n' \
    "$fixture/tests/cases/example.py" "$fixture/tests/cases/example.py" > "$fixture/expected"
printf 'compare --prepare\nmpi -np 1\nscript %s argument with spaces\ncompare %s\n' \
    "$fixture/tests/cases/second.py" "$fixture/tests/cases/second.py" >> "$fixture/expected"
diff -u "$fixture/expected" "$TEST_LOG"
