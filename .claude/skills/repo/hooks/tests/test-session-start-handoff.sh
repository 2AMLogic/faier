#!/usr/bin/env bash
set -euo pipefail

repo_root=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../../../.." && pwd -P)
reader="$repo_root/.claude/skills/repo/hooks/session-start-handoff.sh"
bridge=$(jq -er '."repo-skills-handoff".SessionStart[] | select(.type == "command") | .command' \
    "$repo_root/.agents/hooks.json")

unset LOOM_HEADLESS_SESSION LOOM_ROLE LOOM_SWEEP_ID REPO_HANDOFF_SIBLING_ROOT

scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
checkout="$scratch/checkout with spaces"
note="$checkout/.claude/handoff.md"
mkdir -p "$checkout/.claude" "$checkout/subdir" "$scratch/outside"
git init -q --template= "$checkout"
git -C "$checkout" config core.excludesFile /dev/null
printf '%s\n' 'Synthetic handoff body' > "$note"
printf '%s\n' 'Synthetic file outside the checkout' > "$scratch/outside/handoff.md"

claude_payload=$(jq -cn --arg cwd "$checkout/subdir" '{cwd: $cwd, source: "startup"}')
agy_payload=$(jq -cn --arg cwd "$checkout/subdir" '{cwd: $cwd, hookEventName: "SessionStart"}')

run_agy() (
    cd -- "$repo_root/.agents"
    "$bridge" <<< "$agy_payload"
)

failures=0
# Without this pin a Repo Skills resync or reinstall replaces the patched reader.
if grep -Fxq '.claude/skills/repo/hooks/session-start-handoff.sh' "$repo_root/.repo/resync-ignore"; then
    printf 'PASS patched reader is pinned against resync\n'
else
    printf 'FAIL patched reader is pinned against resync\n' >&2
    failures=$((failures + 1))
fi
expect_silence() {
    local label=$1 claude agy
    claude=$("$reader" <<< "$claude_payload")
    agy=$(run_agy)
    if [[ -z "$claude" && "$agy" == '{}' ]]; then
        printf 'PASS %s\n' "$label"
    else
        printf 'FAIL %s\n' "$label" >&2
        failures=$((failures + 1))
    fi
}

expect_silence 'unignored handoff'
printf '%s\n' '/.claude/handoff.md' > "$checkout/.gitignore"
"$reader" <<< "$claude_payload" | jq -e '
    .hookSpecificOutput | .hookEventName == "SessionStart" and
    (.additionalContext | contains("Synthetic handoff body"))' >/dev/null
run_agy | jq -e '.injectSteps[0].systemMessage.systemMessage | contains("Synthetic handoff body")' >/dev/null
printf 'PASS ignored local handoff in an interactive session\n'

LOOM_HEADLESS_SESSION=1 expect_silence 'headless session with no role'
LOOM_ROLE=judge expect_silence 'named role session'
LOOM_SWEEP_ID='test' expect_silence 'sweep session with no role'

mv -- "$note" "$checkout/.claude/local.md"
ln -s local.md "$note"
expect_silence 'handoff symlink to a file inside the checkout'
unlink "$note"
ln -s "$scratch/outside/handoff.md" "$note"
expect_silence 'handoff symlink to a file outside the checkout'
unlink "$note"

mv -- "$checkout/.claude" "$scratch/saved-claude"
ln -s "$scratch/outside" "$checkout/.claude"
expect_silence 'symlinked .claude directory'
unlink "$checkout/.claude"
mv -- "$scratch/saved-claude" "$checkout/.claude"

mv -- "$checkout/.claude/local.md" "$note"
git -C "$checkout" add -f -- .claude/handoff.md
expect_silence 'tracked handoff even with an ignore rule'

[[ "$failures" == 0 ]]
