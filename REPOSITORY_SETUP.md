# GitHub repository setup (Windows CMD)

Target repository:

- Owner: `merajgolbedaghe-ops`
- Repository: `PXD021538-Computational-Audit`
- Visibility: **Public**
- URL after creation: `https://github.com/merajgolbedaghe-ops/PXD021538-Computational-Audit`

## 1. Create an empty repository

Open <https://github.com/new> while signed in as `merajgolbedaghe-ops`.

Set the repository name to `PXD021538-Computational-Audit`, select **Public**, and leave the options to add a README, `.gitignore`, or license unchecked. This folder already contains those project files.

## 2. Extract this release package

Extract the ZIP to a stable local path, for example:

`G:\python projects\PXD021538_Computational_Audit_Code_v0.1.1`

Open Windows **CMD** in that folder. Do not include your `.venv` directory in Git; it is excluded by `.gitignore`.

## 3. Initialize and push

Run these commands in CMD, one at a time:

```cmd
cd /d "G:\python projects\PXD021538_Computational_Audit_Code_v0.1.1"
git init
git add .
git status --short
git diff --cached --stat
git commit -m "Release reproducible computational audit code v0.1.1"
git branch -M main
git remote add origin https://github.com/merajgolbedaghe-ops/PXD021538-Computational-Audit.git
git push -u origin main
```

Before `git commit`, inspect `git status --short` and make sure no `.venv`, personal files, raw mass-spectrometry files, or unrelated workbooks are staged.

## 4. Verify the public repository

After the push:

- Open the repository URL and confirm the README, LICENSE, DATA_LICENSE.md, code, tests, and figures are visible.
- Open the **Actions** tab and verify that the `tests` workflow completes successfully for the configured Python versions.
- Keep the tag/DOI steps in `PUBLISHING_CHECKLIST.md` for after the initial repository is verified.
