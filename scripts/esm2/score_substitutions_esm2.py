#!/usr/bin/env python3
"""
score_substitutions_esm2.py

Score every E and NS5 substitution with an ESM-2 masked marginal likelihood.

A substitution is scored on its reference region, which stands in for the wild type.
The position is masked, the model predicts the amino acids there, and the score is
log p(contig residue) - log p(reference residue), so a negative score means the model
finds the observed residue less likely than the reference one.

Only the distinct reference, region and position triples go through the model, so a
position several contigs share costs one forward pass rather than one each.

Inputs:
    --templates      reference_regions.faa, headers ACCESSION|REGION
    --substitutions  substitutions.tsv from build_substitution_table.py
    --model          a HuggingFace ESM-2 checkpoint, downloaded on first use

Outputs:
    --out-scores    substitution_scores.tsv, the substitutions plus their scores
    --out-logprobs  position_logprobs.tsv, the log probability of all 20 amino acids
"""

import argparse
import csv
import os
import sys
import time

# Set the residues the model is scored on, in the order the output columns use
AA = "ACDEFGHIKLMNPQRSTVWY"


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--templates", required=True)
    parser.add_argument("--substitutions", required=True)
    parser.add_argument("--out-scores", required=True)
    parser.add_argument("--out-logprobs", required=True)
    parser.add_argument("--model", default="facebook/esm2_t33_650M_UR50D")
    parser.add_argument("--batch-size", type=int, default=8)
    parser.add_argument("--threads", type=int, default=0,
                        help="torch CPU threads, 0 leaves the default alone")
    args = parser.parse_args()

    try:
        import torch
        from transformers import AutoModelForMaskedLM, AutoTokenizer
    except ImportError as err:
        sys.exit("needs torch and transformers in the active env (%s)\n"
                 "  pip install torch --index-url https://download.pytorch.org/whl/cpu\n"
                 "  pip install transformers" % err)

    if args.threads:
        torch.set_num_threads(args.threads)

    templates = read_fasta(args.templates)
    with open(args.substitutions) as handle:
        subs = list(csv.DictReader(handle, delimiter="\t"))

    # Step 1: collect the distinct positions each template needs scored
    wanted = {}
    for row in subs:
        key = "%s|%s" % (row["reference"], row["region"])
        wanted.setdefault(key, set()).add(int(row["ref_position"]))
    total = sum(len(v) for v in wanted.values())
    # A pass costs roughly the square of the template length, so count the work that way
    # rather than by position, or the estimate jumps when NS5 follows E
    total_work = sum(len(v) * len(templates.get(k, "")) ** 2 for k, v in wanted.items())
    print("templates: %d  positions to score: %d" % (len(wanted), total), file=sys.stderr)

    # Step 2: load the model
    print("loading", args.model, file=sys.stderr)
    tokenizer = AutoTokenizer.from_pretrained(args.model)
    model = AutoModelForMaskedLM.from_pretrained(args.model)
    model.eval()
    aa_ids = [tokenizer.convert_tokens_to_ids(a) for a in AA]

    # Step 3: mask one position at a time and keep the log probabilities there
    logprobs = {}
    done = work_done = 0
    started = time.time()
    for key in sorted(wanted):
        if key not in templates:
            print("no template for", key, file=sys.stderr)
            continue
        sequence = templates[key]
        positions = sorted(wanted[key])
        base = tokenizer(sequence, return_tensors="pt")["input_ids"][0]

        # Check the offset first, as a shifted index would quietly give wrong numbers
        for position in positions[:3]:
            token = tokenizer.convert_ids_to_tokens(int(base[position]))
            if token != sequence[position - 1]:
                sys.exit("token offset mismatch in %s at %d: got %s, expected %s"
                         % (key, position, token, sequence[position - 1]))

        for start in range(0, len(positions), args.batch_size):
            chunk = positions[start:start + args.batch_size]
            batch = base.repeat(len(chunk), 1)
            for i, position in enumerate(chunk):
                # The input_ids row carries a leading cls token, so position p sits at index p
                batch[i, position] = tokenizer.mask_token_id
            with torch.no_grad():
                logits = model(input_ids=batch).logits
            for i, position in enumerate(chunk):
                row = torch.log_softmax(logits[i, position], dim=-1)
                logprobs[(key, position)] = {a: float(row[j]) for a, j in zip(AA, aa_ids)}
            done += len(chunk)
            work_done += len(chunk) * len(sequence) ** 2
            if done % 50 < args.batch_size:
                elapsed = max(time.time() - started, 1e-9)
                left = (total_work - work_done) / work_done * elapsed
                print("  %d/%d positions, %.1f per minute, about %d min left, eta %s"
                      % (done, total, done / elapsed * 60, round(left / 60),
                         time.strftime("%H:%M", time.localtime(time.time() + left))),
                      file=sys.stderr)

    # Step 4: write the per position log probabilities
    with open(args.out_logprobs, "w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["template", "position", "template_aa"] + list(AA))
        for (key, position), row in sorted(logprobs.items()):
            writer.writerow([key, position, templates[key][position - 1]]
                            + ["%.4f" % row[a] for a in AA])

    # Step 5: attach the scores to the substitutions
    fields = list(subs[0].keys()) + ["logp_ref", "logp_contig", "masked_marginal", "model"]
    with open(args.out_scores, "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        missing = 0
        for row in subs:
            key = "%s|%s" % (row["reference"], row["region"])
            entry = logprobs.get((key, int(row["ref_position"])))
            out = dict(row)
            if entry is None:
                missing += 1
                out.update(logp_ref="", logp_contig="", masked_marginal="",
                           model=os.path.basename(args.model))
            else:
                ref, contig = entry[row["ref_aa"]], entry[row["contig_aa"]]
                out.update(logp_ref="%.4f" % ref, logp_contig="%.4f" % contig,
                           masked_marginal="%.4f" % (contig - ref),
                           model=os.path.basename(args.model))
            writer.writerow(out)
    print("scored %d of %d substitutions" % (len(subs) - missing, len(subs)), file=sys.stderr)


if __name__ == "__main__":
    main()
