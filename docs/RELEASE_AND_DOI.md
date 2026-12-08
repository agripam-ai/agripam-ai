# Version 1.0.0 release and DOI checklist

Do not create the final tag until the competition version has been frozen and
the checks below pass on the exact commit intended for publication.

## 1. Confirm release metadata

- Replace `AgriPAM team` in `CITATION.cff` and `.zenodo.json` with the final
  creator list in publication order.
- Add affiliations and ORCID identifiers where available.
- Confirm the MIT licence and public contact address.
- Confirm that sensitive, private or restricted laboratory data are absent.
- Replace `release pending` in `CHANGELOG.md` with the release date.

## 2. Freeze and verify the competition version

```bash
git status --short
python -m unittest discover -s tests
docker build -t agripam:1.0.0 .
git diff --check
```

Record the test count, application URL and release commit in the competition
report. Test the public example without authentication in a private browser
window and confirm that the exported files reproduce the documented example.

## 3. Deposit the archive on Zenodo

The GitHub-to-Zenodo webhook was attempted for this release and was not created
on `agripam-ai/agripam-ai`; the repository carried only the Streamlit deploy
hook. The release was therefore deposited by hand, which has one advantage the
webhook route cannot offer: the DOI is reserved before the archive is built, so
the archive itself contains the DOI that cites it.

1. Sign in to Zenodo with the account that will own the record.
2. Start a new upload and, before attaching any file, use **Reserve DOI** so the
   identifier exists while the release files are still being prepared.
3. Write the reserved **version DOI** into `CITATION.cff`, `README.md`, the
   `CHANGELOG.md` entry and the manuscript's data-availability statement, then
   commit. Only now create the tag, so the tagged tree cites its own archive.
4. Attach the source archive of that exact tag and publish the record.

Zenodo displays the **concept DOI**, which resolves to the latest version, only
after the record is published. Record it then; the version DOI is what the
manuscript cites.

To restore automatic archiving for later releases, enable the repository in
Zenodo's GitHub integration, which creates the release webhook. The connection
is not retroactive and will not archive `v1.0.0`.

## 4. Create the immutable release

After the final commit has been pushed and reviewed:

```bash
git tag -a v1.0.0 -m "AgriPAM v1.0.0 competition and manuscript release"
git push origin main
git push origin v1.0.0
```

On GitHub, create a release from `v1.0.0`, use the corresponding section of
`CHANGELOG.md` as the release notes, and publish it. Do not move or reuse this
tag after Zenodo has archived it; corrections require a new version.

## 5. Verify the Zenodo archive

- Confirm that the attached archive is the source tree of the published tag and
  not of a later commit. Compare its checksum against the archive built locally
  from the tag.
- Check title, creators, version, licence, keywords and related URLs.
- Record both identifiers:
  - the **version DOI**, which identifies exactly `v1.0.0`;
  - the **concept DOI**, which resolves to the latest archived version.

Use the version DOI for the reproducible manuscript release. Use the concept
DOI on the project page when readers should reach the latest release.

## 6. Update citation surfaces

After Zenodo assigns the DOI:

- add `doi:` to `CITATION.cff` using the version DOI;
- add the DOI badge and citation text to `README.md`;
- replace the provisional repository statement in the manuscript;
- cite the software release in the manuscript reference list;
- confirm that the manuscript names the exact version and commit.

