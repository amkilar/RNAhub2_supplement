## Cloning This Repository

Clone the main repository:

```bash
git clone <MAIN_REPO_URL>
cd <MAIN_REPO_DIRECTORY>
```


Initialize and download the manuscript submodule:

```bash
git submodule update --init --recursive
```

If prompted for credentials for `git.overleaf.com`, enter:

- username: `git`
- password: your Overleaf Git token



## Daily Manuscript Workflow

### A. Get the latest manuscript version from Overleaf

From the root of the main repository:

```bash
cd RNAhub_v2.0_manuscript
git pull origin master
cd ..
```

Notes:

- Overleaf only accepts pushes to the `master` branch.
- If someone edited the manuscript directly in Overleaf, `git pull origin master` brings those changes into your local submodule copy.

### B. Edit the manuscript locally

Make your changes inside:

```text
RNAhub_v2.0_manuscript/
```

### C. Commit and push the manuscript to Overleaf

From inside the manuscript directory:

```bash
cd RNAhub_v2.0_manuscript
git status
git add .
git commit -m "Update manuscript"
git push origin master
```

This updates the manuscript on Overleaf.

### D. Record the new manuscript version in the main repository

After pushing the manuscript, go back to the main repository root:

```bash
cd ..
git status
git add RNAhub_v2.0_manuscript
git commit -m "Update manuscript submodule pointer"
git push
```

This second commit is important. It tells the main repository which exact manuscript revision should be associated with the data/code state.


## Useful Checks

See the current manuscript commit tracked by the main repository:

```bash
git submodule status
```

See whether the manuscript submodule has local uncommitted changes:

```bash
cd RNAhub_v2.0_manuscript
git status
```


## Summary

When working with the manuscript submodule, remember the two levels:

1. `RNAhub_v2.0_manuscript/` is its own Git repository connected to Overleaf.
2. The main repository tracks which manuscript commit should be used.
