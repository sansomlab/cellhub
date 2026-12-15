import os
import requests

from argparse import ArgumentParser as AP

ZENODO_URL = "https://zenodo.org/records"


def download_file(url: str, fpath: str, overwrite: bool) -> None:
    """Download a file from the specified URL."""
    if os.path.isfile(fpath) and not overwrite:
        print(f"Skipping existing file: {fpath}")
    else:
        tmppath = f"{fpath}.part"
        try:
            with requests.get(url, stream=True, timeout=30) as res:
                res.raise_for_status()

                with open(tmppath, "wb") as file:
                    for chunk in res.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            file.write(chunk)

            os.replace(tmppath, fpath)
        finally:
            if os.path.exists(tmppath):
                os.remove(tmppath)


if __name__ == "__main__":
    p = AP(description="Download the NicheNet resources.")
    p.add_argument("outdir", type=str, help="Directory for the downloaded resources.")
    p.add_argument(
        "--species",
        default="mouse",
        help="Species for which to download NicheNet resources.",
        choices=["mouse", "human"],
    )
    p.add_argument(
        "--redownload", action="store_true", help="To re-download existing files."
    )
    args = p.parse_args()

    if not os.path.isdir(args.outdir):
        raise FileNotFoundError(f"Output directory does not exist: {args.outdir}")

    # Download NicheNet pickle files for the specified species
    fname = f"nichenet_{args.species}.pkl"
    fpath = os.path.join(args.outdir, fname)
    download_file(f"{ZENODO_URL}/17061000/files/{fname}", fpath, args.overwrite)

    # Download NicheNet gene information
    fname = f"geneinfo_alias_{args.species}.csv"
    fpath = os.path.join(args.outdir, fname)
    download_file(f"{ZENODO_URL}/20395877/files/{fname}", fpath, args.overwrite)

    print("Download complete.")
