# Private GitHub Setup

Use this checklist when you are ready to upload the repository.

## 1. Fill in publication metadata

Edit these files before release:

- `LICENSE`: replace `TODO: Author Name or Institution`.
- `CITATION.cff`: replace author, paper title, journal, DOI, and repository URL.
- `README.md`: update the paper description after the manuscript details are final.

## 2. Initialize Git locally

Run these commands from this directory:

```powershell
git init
git add .
git commit -m "Initial release of TIE phase retrieval code"
```

## 3. Create a private GitHub repository

Option A: GitHub website

1. Create a new repository on GitHub.
2. Set repository visibility to `Private`.
3. Do not add a README, license, or `.gitignore` on GitHub because this folder
   already contains them.
4. Follow the GitHub instructions for pushing an existing local repository.

Option B: GitHub CLI

```powershell
gh repo create OWNER/REPOSITORY --private --source . --remote origin --push
```

## 4. Add collaborators carefully

Only add collaborators who should see the manuscript-associated code before
publication.

## 5. Before making the repository public

Check that the repository contains no raw data, generated results, credentials,
reviewer-only files, or unpublished manuscript drafts.
