# Publishing handle

Recommended repository name: `clear-onyx-exact-kernel`

Recommended present visibility: **private**, shared only with the continuity
recipients while the canonical catalog is being assembled.

Suggested description:

> Exact algebraic kernel, executable receipts, and conservative status register for an independent foundations research program.

## Browser route

1. Create a new empty GitHub repository named `clear-onyx-exact-kernel`.
2. Set it to **Private**.
3. Do not initialize it with a README, `.gitignore`, or license.
4. Upload the contents of this directory, not the outer zip file.
5. Commit with: `Add continuity snapshot 2026-08-22`.
6. Confirm the **Verify exact kernel** action passes.
7. Invite only the intended continuity readers.

## Command-line route

After setting the author name and email that should appear in repository
history:

```bash
git init -b main
git add .
git commit -m "Add continuity snapshot 2026-08-22"
gh repo create clear-onyx-exact-kernel --private --source=. --remote=origin --push
```

Making the repository public is a later versioned decision. Before doing so,
complete the checklist in `RELEASE_STATUS.md`.

