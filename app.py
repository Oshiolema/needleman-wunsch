# ================================================================
#  Needleman-Wunsch Global Sequence Aligner — Flask Backend
#  Accepts two nucleotide/protein sequences, builds the full
#  scoring matrix, runs traceback, and returns everything
#  needed to animate the matrix and highlight the path.
# ================================================================

from flask import Flask, render_template, request, jsonify
import os

aligner_app = Flask(__name__)

# ── SCORING SCHEME ────────────────────────────────────────────
MATCH_REWARD    =  1   # Score when two bases are identical
MISMATCH_PENALTY = -1  # Score when two bases differ
GAP_PENALTY     = -2   # Score for inserting a gap in either sequence


def run_needleman_wunsch(seq_alpha, seq_beta):
    """
    Builds the Needleman-Wunsch scoring matrix for seq_alpha (rows)
    and seq_beta (columns), then traces back the optimal global alignment.

    Returns a dictionary containing:
      - matrix       : 2D list of scores (rows = seq_alpha, cols = seq_beta)
      - arrows       : 2D list of direction strings per cell ("diag","up","left","diag|up" etc.)
      - traceback    : list of (row, col) tuples showing the traceback path
      - aligned_top  : top aligned sequence string (seq_alpha with gaps)
      - aligned_mid  : match/mismatch indicator string
      - aligned_bot  : bottom aligned sequence string (seq_beta with gaps)
      - final_score  : integer score of the optimal alignment
      - row_labels   : characters of seq_alpha for matrix row headers
      - col_labels   : characters of seq_beta for matrix column headers
    """
    row_count = len(seq_alpha) + 1   # +1 for the gap-initialisation row
    col_count = len(seq_beta)  + 1   # +1 for the gap-initialisation column

    # Initialise matrix and arrow grid with zeroes/empty strings
    score_grid  = [[0] * col_count for _ in range(row_count)]
    arrow_grid  = [[""] * col_count for _ in range(row_count)]

    # ── Fill first row and first column with gap penalties ────
    for row_idx in range(row_count):
        score_grid[row_idx][0] = row_idx * GAP_PENALTY
        arrow_grid[row_idx][0] = "up" if row_idx > 0 else "origin"

    for col_idx in range(col_count):
        score_grid[0][col_idx] = col_idx * GAP_PENALTY
        arrow_grid[0][col_idx] = "left" if col_idx > 0 else "origin"

    # ── Fill the rest of the matrix ───────────────────────────
    for row_idx in range(1, row_count):
        for col_idx in range(1, col_count):
            base_alpha = seq_alpha[row_idx - 1]
            base_beta  = seq_beta[col_idx - 1]

            # Diagonal: match or mismatch
            similarity = MATCH_REWARD if base_alpha == base_beta else MISMATCH_PENALTY
            diagonal_score = score_grid[row_idx - 1][col_idx - 1] + similarity

            # Up: gap in seq_beta
            upward_score   = score_grid[row_idx - 1][col_idx] + GAP_PENALTY

            # Left: gap in seq_alpha
            leftward_score = score_grid[row_idx][col_idx - 1] + GAP_PENALTY

            best_score = max(diagonal_score, upward_score, leftward_score)
            score_grid[row_idx][col_idx] = best_score

            # Record which direction(s) achieved the best score
            chosen_directions = []
            if diagonal_score == best_score:
                chosen_directions.append("diag")
            if upward_score == best_score:
                chosen_directions.append("up")
            if leftward_score == best_score:
                chosen_directions.append("left")
            arrow_grid[row_idx][col_idx] = "|".join(chosen_directions)

    # ── Traceback from bottom-right to top-left ───────────────
    traceback_path = []
    tb_row = row_count - 1
    tb_col = col_count - 1

    top_alignment = []
    bot_alignment = []

    while tb_row > 0 or tb_col > 0:
        traceback_path.append((tb_row, tb_col))
        current_directions = arrow_grid[tb_row][tb_col]

        # Priority: diagonal > up > left (standard NW traceback)
        if "diag" in current_directions and tb_row > 0 and tb_col > 0:
            top_alignment.append(seq_alpha[tb_row - 1])
            bot_alignment.append(seq_beta[tb_col - 1])
            tb_row -= 1
            tb_col -= 1
        elif "up" in current_directions and tb_row > 0:
            top_alignment.append(seq_alpha[tb_row - 1])
            bot_alignment.append("-")
            tb_row -= 1
        else:
            top_alignment.append("-")
            bot_alignment.append(seq_beta[tb_col - 1])
            tb_col -= 1

    traceback_path.append((0, 0))  # include the origin cell

    # Reverse because we traced from end to start
    top_alignment.reverse()
    bot_alignment.reverse()

    # Build the middle match/mismatch row
    mid_alignment = []
    for char_a, char_b in zip(top_alignment, bot_alignment):
        if char_a == char_b:
            mid_alignment.append("|")
        elif char_a == "-" or char_b == "-":
            mid_alignment.append(" ")
        else:
            mid_alignment.append(".")

    final_alignment_score = score_grid[row_count - 1][col_count - 1]

    return {
        "matrix":      score_grid,
        "arrows":      arrow_grid,
        "traceback":   traceback_path,
        "aligned_top": "".join(top_alignment),
        "aligned_mid": "".join(mid_alignment),
        "aligned_bot": "".join(bot_alignment),
        "final_score": final_alignment_score,
        "row_labels":  list(seq_alpha),
        "col_labels":  list(seq_beta),
    }


# ── ROUTES ────────────────────────────────────────────────────

@aligner_app.route("/")
def homepage():
    return render_template("index.html")


@aligner_app.route("/align", methods=["POST"])
def perform_alignment():
    payload      = request.get_json()
    raw_seq_one  = payload.get("sequence_one", "").strip().upper()
    raw_seq_two  = payload.get("sequence_two", "").strip().upper()

    # Basic validation
    if not raw_seq_one or not raw_seq_two:
        return jsonify({"success": False, "error": "Both sequences are required."}), 400

    if len(raw_seq_one) > 20 or len(raw_seq_two) > 20:
        return jsonify({"success": False, "error": "Please keep sequences to 20 characters or fewer so the matrix fits on screen."}), 400

    allowed_chars = set("ATGCURNDQEHILKMFPSWYVBZX-")
    bad_one = set(raw_seq_one) - allowed_chars
    bad_two = set(raw_seq_two) - allowed_chars
    if bad_one or bad_two:
        bad_all = bad_one | bad_two
        return jsonify({"success": False, "error": f"Invalid characters found: {', '.join(sorted(bad_all))}"}), 400

    result = run_needleman_wunsch(raw_seq_one, raw_seq_two)
    result["success"]      = True
    result["sequence_one"] = raw_seq_one
    result["sequence_two"] = raw_seq_two
    result["match_score"]  = MATCH_REWARD
    result["mismatch_score"] = MISMATCH_PENALTY
    result["gap_score"]    = GAP_PENALTY

    return jsonify(result)


if __name__ == "__main__":
    port = int(os.environ.get("PORT", 5000))
    aligner_app.run(host="0.0.0.0", port=port, debug=False)