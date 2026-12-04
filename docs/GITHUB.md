# Git and GitHub workflow

Use an access-controlled repository and follow local rules for code sharing.
Never commit patient identifiers, variants, BAMs, reference data, outputs,
logs, credentials or `config/local.env`. The project's `.gitignore` is a
whitelist and a safeguard, not a substitute for reviewing every staged file.
Do not use `git add -f` on sensitive data. Review example fixtures and
documentation before publishing; do not assume they are anonymized.

To create a new repository, first create an empty **private** repository
named `kga-splice-pipeline-v1` under `bdlarsen` on GitHub. From the project
directory, only if it is not already a Git repository:

```bash
git init -b main
git -c safe.directory="$(pwd -P)" status --short
git -c safe.directory="$(pwd -P)" add -n -A
```

Inspect the proposed file list. Then stage and inspect the actual content:

```bash
git -c safe.directory="$(pwd -P)" add -A
git -c safe.directory="$(pwd -P)" diff --cached --stat
git -c safe.directory="$(pwd -P)" diff --cached
```

Only after approval:

commit and push
```bash
cd /drift/RNA/TotalRNA_Splice/kga-splice-pipeline-v1
SAFE="$(pwd -P)"

git -c safe.directory="$SAFE" config --local core.sshCommand \
  "ssh -i $HOME/.ssh/id_ed25519_clinv1 -o IdentitiesOnly=yes"

git -c safe.directory="$SAFE" status --short
git -c safe.directory="$SAFE" add -A
git -c safe.directory="$SAFE" diff --cached --stat
git -c safe.directory="$SAFE" diff --cached

git -c safe.directory="$SAFE" commit \
  -m "Add fully synthetic BRCA1 report demo" \
  -m "Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"

git -c safe.directory="$SAFE" push origin main
```

Alternative commit and push method
```bash
git -c safe.directory="$(pwd -P)" commit -m "Initial KGA Splice Pipeline"
git -c safe.directory="$(pwd -P)" remote add origin git@github.com:bdlarsen/kga-splice-pipeline-v1.git
git -c safe.directory="$(pwd -P)" push -u origin main
```

fetch
```bash
cd /resources/scripts/kga-splice-pipeline-v1
SAFE="$(pwd -P)"

git -c safe.directory="$SAFE" config --local core.sshCommand \
  "ssh -i $HOME/.ssh/id_ed25519_clinv1 -o IdentitiesOnly=yes"

git -c safe.directory="$SAFE" fetch origin main
git -c safe.directory="$SAFE" reset --hard origin/main
git -c safe.directory="$SAFE" --no-pager log -1 --oneline
```


`safe.directory` applies only to each invocation and addresses a possible
shared-filesystem ownership warning; it is not an access-control mechanism.
An SSH key is used by the local SSH agent or key configuration; do not put
private keys or access tokens in documentation, command lines or remote URLs.
The repository is not created by this guide.

For subsequent changes, inspect `git status --short`, stage only intended
files, inspect the staged diff, commit, and push. To update a clone, inspect
local changes first, then use `git pull`; do not overwrite local settings or
patient outputs. On shared storage, apply the same scoped `safe.directory`
option when required. For authentication and repository access, use the
organization's approved SSH setup.
