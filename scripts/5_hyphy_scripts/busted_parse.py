import os
import json
import csv
import argparse


def extract_pvalue(json_data):
    try:
        return json_data["test results"]["p-value"]
    except KeyError:
        return None


def main(input_dir, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    results_path = os.path.join(output_dir, "busted_results.csv")
    sig_results_path = os.path.join(output_dir, "busted_sig_results.txt")
    
    total_files = 0
    processed_count = 0
    sig_count = 0

    with open(results_path, "w", newline="") as res_file, \
         open(sig_results_path, "w") as sig_file:

        res_writer = csv.writer(res_file)

        # header for CSV only
        res_writer.writerow(["filename", "p_value", "significant"])

        # filter for json files to get a total count
        json_files = [f for f in os.listdir(input_dir) if f.endswith(".json")]
        total_files = len(json_files)

        for filename in os.listdir(input_dir):
            processed_count += 1
            if not filename.endswith(".json"):
                continue

            print(f"[{processed_count}/{total_files}] Processing: {filename}", end="\r")

            filepath = os.path.join(input_dir, filename)

            try:
                with open(filepath, "r") as f:
                    data = json.load(f)

                pval = extract_pvalue(data)

                if pval is None:
                    continue

                significant = pval < 0.05

                # write full results CSV
                res_writer.writerow([filename, pval, significant])

                # write only significant filenames (no header)
                if significant:
                    sig_file.write(os.path.splitext(filename)[0] + "\n")

            except Exception as e:
                print(f"Error processing {filename}: {e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Parse BUSTED JSON results")
    parser.add_argument("-i", "--input", required=True, help="Input folder with JSON files")
    parser.add_argument("-o", "--output", required=True, help="Output folder")

    args = parser.parse_args()

    main(args.input, args.output)
