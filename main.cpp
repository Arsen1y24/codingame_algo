#include <bits/stdc++.h>
using namespace std;
#pragma GCC optimize("O3, unroll-loops")

static const int W = 19;
static const int H = 10;
static const int MAX_SIM_STEPS = 2000;
static const double TIME_LIMIT = 0.93;
static const int NUM_SEARCHES = 3;
static const int MAX_ARROWS = 60;
static const double COVERAGE_ALPHA = 2.8;

static const int DX4[4] = {0, 1, 0, -1};
static const int DY4[4] = {-1, 0, 1, 0};
static const char DIR_CHAR[4] = {'U', 'R', 'D', 'L'};

struct Robot {
    int x, y, dir;
};

static std::mt19937 rng((unsigned)chrono::steady_clock::now().time_since_epoch().count());
static uniform_real_distribution<double> uni01(0.0, 1.0);

vector<string> baseGrid(H);
vector<Robot> robots;
vector<pair<int, int>> cand;
int pos2cand[H * W];
int baseArrow[H * W];

inline int posIdx(int x, int y) {
    return y * W + x;
}
inline int wrapX(int x) {
    x %= W;
    if (x < 0) x += W;
    return x;
}
inline int wrapY(int y) { y %= H;
    if (y < 0) y += H;
    return y;
}

static int visitedStateStamp[H * W * 4];
static int visitedCellStamp[H * W];
static int globalStamp = 1;

int simulate_board(const vector<uint8_t>& genes, int maxSteps = MAX_SIM_STEPS) {
    int total = 0;
    int nCand = (int)cand.size();
    int stampBase = ++globalStamp;
    for (const Robot& r : robots) {
        ++globalStamp;
        int stamp = globalStamp;
        int x = r.x, y = r.y, d = r.dir;
        int b = baseArrow[posIdx(x, y)];
        if (b >= 0)
            d = b;
        else {
            int ci = pos2cand[posIdx(x, y)];
            if (ci >= 0 && genes[ci] > 0) d = genes[ci] - 1;
        }
        int stateIndex = (posIdx(x, y) * 4) + d;
        visitedStateStamp[stateIndex] = stamp;
        ++globalStamp;
        int cellStamp = ++globalStamp;
        visitedCellStamp[posIdx(x, y)] = cellStamp;
        int uniqueCells = 1;
        int steps = 0;
        while (steps < maxSteps) {
            x = wrapX(x + DX4[d]);
            y = wrapY(y + DY4[d]);
            steps++;
            int p = posIdx(x, y);
            if (baseGrid[y][x] == '#') break;
            if (visitedCellStamp[p] != cellStamp) {
                visitedCellStamp[p] = cellStamp;
                uniqueCells++;
            }
            int ba = baseArrow[p];
            if (ba >= 0) d = ba;
            else {
                int ci = pos2cand[p];
                if (ci >= 0 && genes[ci] > 0) d = genes[ci] - 1;
            }
            int si = p * 4 + d;
            if (visitedStateStamp[si] == stamp) break;
            visitedStateStamp[si] = stamp;
        }
        total += steps + (int)round(COVERAGE_ALPHA * uniqueCells);
    }
    return total;
}

void generate_candidates() {
    cand.clear();
    for (int i = 0; i < H * W; i++) pos2cand[i] = -1;
    vector<vector<bool>> mark(H, vector<bool>(W, false));
    auto add = [&](int x, int y) {
        if (baseGrid[y][x] == '.' && !mark[y][x]) {
            mark[y][x] = true;
            pos2cand[posIdx(x, y)] = (int)cand.size();
            cand.emplace_back(x, y);
        }
    };
    for (int x = 0; x < W; x++) {
        add(x, 0);
        add(x, H - 1);
    }
    for (int y = 0; y < H; y++) {
        add(0, y);
        add(W - 1, y);
    }
    const int BAND = 6;
    for (const Robot& r : robots) {
        for (int dx = -BAND; dx <= BAND; ++dx) {
            for (int dy = -BAND; dy <= BAND; ++dy) {
                add(wrapX(r.x + dx), wrapY(r.y + dy));
            }
        }
    }
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
        if (baseGrid[y][x] != '.')
            continue;
        bool nearVoid = false;
        for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
            if (dx == 0 && dy == 0)
                continue;
            int nx = wrapX(x + dx), ny = wrapY(y + dy);
            if (baseGrid[ny][nx] == '#')
                nearVoid = true;
        }
        if (nearVoid) add(x, y);
    }
    if (cand.empty()) {
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++)
                add(x, y);
    }
    if ((int)cand.size() > 300) {
        vector<pair<int, int>> old = cand;
        cand.clear();
        for (int i = 0; i < 300; i++) {
            pos2cand[posIdx(old[i].first, old[i].second)] = i;
            cand.push_back(old[i]);
        }
    }
}

void compute_base_arrows() {
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
        char c = baseGrid[y][x];
        if (c == 'U') baseArrow[posIdx(x, y)] = 0;
        else if (c == 'R') baseArrow[posIdx(x, y)] = 1;
        else if (c == 'D') baseArrow[posIdx(x, y)] = 2;
        else if (c == 'L') baseArrow[posIdx(x, y)] = 3;
        else baseArrow[posIdx(x, y)] = -1;
    }
}

inline void mut_single(vector<uint8_t>& genes) {
    if (cand.empty()) return;
    int i = rng() % cand.size();
    if (genes[i] == 0) genes[i] = 1 + (rng() % 4);
    else genes[i] = (uni01(rng) < 0.5 ? 1 + (rng() % 4) : 0);
}

inline void mut_two_disjoint(vector<uint8_t>& genes) {
    if (cand.empty()) return;
    for (int t = 0; t < 2; t++) {
        int i = rng() % cand.size();
        if (genes[i] == 0)
            genes[i] = 1 + (rng() % 4);
        else genes[i] = (uni01(rng) < 0.5 ? 1 + (rng() % 4) : 0);
    }
}

inline void mut_delete_star(vector<uint8_t>& genes) {
    if (cand.empty()) return;
    int centerIdx = rng() % cand.size();
    int cx = cand[centerIdx].first, cy = cand[centerIdx].second;
    const int sx[5] = {0, 1, -1, 0, 0}, sy[5] = {0, 0, 0, 1, -1};
    for (int k = 0; k < 5; k++) {
        int x = wrapX(cx + sx[k]), y = wrapY(cy + sy[k]);
        int p = pos2cand[posIdx(x, y)];
        if (p >= 0) genes[p] = 0;
    }
}

inline void mut_place_star(vector<uint8_t>& genes) {
    if (cand.empty()) return;
    int centerIdx = rng() % cand.size();
    int cx = cand[centerIdx].first, cy = cand[centerIdx].second;
    const int sx[5] = {0, 1, -1, 0, 0}, sy[5] = {0, 0, 0, 1, -1};
    for (int k = 0; k < 5; k++) {
        int x = wrapX(cx + sx[k]), y = wrapY(cy + sy[k]);
        int p = pos2cand[posIdx(x, y)];
        if (p >= 0) {
            if (genes[p] == 0) genes[p] = 1 + (rng() % 4);
            else genes[p] = (uni01(rng) < 0.5 ? 1 + (rng() % 4) : 0);
        }
    }
}

inline void apply_mutation(vector<uint8_t>& genes) {
    double r = uni01(rng);
    if (r < 0.30) mut_single(genes);
    else if (r < 0.50) mut_two_disjoint(genes);
    else if (r < 0.85) mut_delete_star(genes);
    else mut_place_star(genes);
}

void micro_sa_block(vector<uint8_t>& genes, int& genesScore, double timeFrac) {
    if (cand.empty()) return;
    int tries = 80;
    int center = rng() % cand.size();
    int cx = cand[center].first, cy = cand[center].second;
    vector<int> block;
    for (int dx = -2; dx <= 2; dx++)
        for (int dy = -2; dy <= 2; dy++) {
            int x = wrapX(cx + dx), y = wrapY(cy + dy);
            int p = pos2cand[posIdx(x, y)];
            if (p >= 0) block.push_back(p);
    }
    if (block.empty()) return;
    vector<uint8_t> bestLocalGenes = genes;
    int bestLocalScore = genesScore;
    vector<uint8_t> work = genes;
    for (int t = 0; t < tries; t++) {
        int ops = 1 + (rng() % 3);
        for (int k = 0; k < ops; k++) {
            int id = block[rng() % block.size()];
            if (work[id] == 0) work[id] = 1 + (rng() % 4);
            else work[id] = (uni01(rng) < 0.5 ? 1 + (rng() % 4) : 0);
        }
        int sc = simulate_board(work);
        if (sc > bestLocalScore) {
            bestLocalScore = sc;
            bestLocalGenes = work;
        } else {
            if (uni01(rng) < 0.001) genes = work;
            work = bestLocalGenes;
        }
    }
    genes = bestLocalGenes;
    genesScore = bestLocalScore;
}

void prune_greedy(vector<uint8_t>& genes, int& score) {
    bool changed = true;
    int nc = (int)cand.size();
    while (changed) {
        changed = false;
        for (int i = 0; i < nc; i++) {
            if (genes[i] == 0) continue;
            uint8_t backup = genes[i];
            genes[i] = 0;
            int sc = simulate_board(genes);
            if (sc >= score) {
                score = sc;
                changed = true;
                break;
            } else genes[i] = backup;
        }
    }
}

void apply_first_turn_rescue(vector<uint8_t>& genes) {
    for (const Robot& r : robots) {
        int nx = wrapX(r.x + DX4[r.dir]);
        int ny = wrapY(r.y + DY4[r.dir]);
        if (baseGrid[ny][nx] == '#') {
            int p = pos2cand[posIdx(r.x, r.y)];
            if (p >= 0 && genes[p] == 0) genes[p] = (uint8_t)(r.dir + 1);
        }
    }
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    for (int i = 0; i < H; i++) {
        string line;
        getline(cin, line);
        if ((int)line.size() < W) {
            i--;
            continue;
        }
        baseGrid[i] = line;
    }

    int RC;
    cin >> RC;
    robots.clear();
    for (int i = 0; i < RC; i++) {
        int x, y;
        char c;
        cin >> x >> y >> c;
        int d = (c == 'U' ? 0 : c == 'R' ? 1 : c == 'D' ? 2 : 3);
        robots.push_back({x, y, d});
    }

    compute_base_arrows();
    generate_candidates();
    int ncand = (int)cand.size();

    if (ncand == 0) {
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++) {
                if (baseGrid[y][x] == '.') {
                    pos2cand[posIdx(x, y)] = (int)cand.size();
                    cand.emplace_back(x, y);
                }
        }
        ncand = (int)cand.size();
    }

    struct Search {
        vector<uint8_t> genes;
        int score;
        vector<uint8_t> bestGenes;
        int bestScore;
        double lastImproveTime;
        int attemptsSinceReset;
        int iterCount;
        Search(int n = 0) : genes(n, 0), score(0), bestGenes(n, 0), bestScore(0), lastImproveTime(0), attemptsSinceReset(0), iterCount(0) {}
    };

    vector<Search> searches;
    searches.reserve(NUM_SEARCHES);
    for (int s = 0; s < NUM_SEARCHES; s++)
        searches.emplace_back(ncand);

    vector<uint8_t> initGenes(ncand, 0);
    for (int i = 0; i < ncand; i++) {
        int x = cand[i].first, y = cand[i].second;
        if (y == 0) initGenes[i] = 2;
        else if (x == W - 1) initGenes[i] = 3;
        else if (y == H - 1) initGenes[i] = 4;
        else if (x == 0) initGenes[i] = 1;
    }

    int placed = 0;
    for (int i = 0; i < ncand; i++) {
        if (initGenes[i] > 0) ++placed;
        if (placed > MAX_ARROWS) initGenes[i] = 0;
    }

    apply_first_turn_rescue(initGenes);
    int initScore = simulate_board(initGenes);

    auto tstart = chrono::steady_clock::now();
    for (int s = 0; s < NUM_SEARCHES; s++) {
        searches[s].genes = initGenes;
        searches[s].score = initScore;
        searches[s].bestGenes = initGenes;
        searches[s].bestScore = initScore;
        searches[s].lastImproveTime = 0.0;
        searches[s].attemptsSinceReset = 0;
        searches[s].iterCount = 0;
    }

    vector<uint8_t> globalBestGenes = initGenes;
    int globalBestScore = initScore;
    const double T0 = 100.0;
    const double RESET_TO_BEST_EVERY = 256.0;
    const double STUCK_RESET_SECONDS = 0.10;

    long long attemptsTotal = 0;
    while (true) {
        auto now = chrono::steady_clock::now();
        double elapsed = chrono::duration<double>(now - tstart).count();
        if (elapsed >= TIME_LIMIT) break;
        for (int s = 0; s < NUM_SEARCHES; s++) {
            Search& st = searches[s];
            ++st.iterCount;
            ++st.attemptsSinceReset;
            vector<uint8_t> candGenes = st.genes;
            int muts = (rng() % 2) + 1;
            for (int m = 0; m < muts; m++) apply_mutation(candGenes);

            int countPlaced = 0;
            for (uint8_t g : candGenes)
                if (g > 0) ++countPlaced;
            if (countPlaced > MAX_ARROWS) {
                int extras = countPlaced - MAX_ARROWS;
                for (int r = 0; r < extras; r++) {
                    int i = rng() % ncand;
                    if (candGenes[i] > 0) candGenes[i] = 0;
                }
            }

            int sc = simulate_board(candGenes);
            ++attemptsTotal;
            double tnorm = elapsed / TIME_LIMIT;
            if (tnorm > 1.0) tnorm = 1.0;
            double T = T0 * exp(-5.0 * tnorm);
            bool accept = false;
            if ((sc > st.score) || (uni01(rng) < exp((sc - st.score) / max(T, 1e-9))))
                accept = true;

            if (accept) {
                st.genes = std::move(candGenes);
                st.score = sc;
                st.attemptsSinceReset = 0;
                st.lastImproveTime = elapsed;
                if (sc > st.bestScore) {
                    st.bestScore = sc;
                    st.bestGenes = st.genes;
                }
                if (sc > globalBestScore) {
                    globalBestScore = sc;
                    globalBestGenes = st.genes;
                }
            }

            if ((st.iterCount & ((int)RESET_TO_BEST_EVERY - 1)) == 0) {
                st.genes = st.bestGenes;
                st.score = st.bestScore;
            }

            if (elapsed - st.lastImproveTime > STUCK_RESET_SECONDS) {
                vector<uint8_t> emptyGenes(ncand, 0);
                apply_first_turn_rescue(emptyGenes);
                st.genes = emptyGenes;
                st.score = simulate_board(st.genes);
                st.lastImproveTime = elapsed;
            }

            if ((st.iterCount & 127) == 0) {
                micro_sa_block(st.genes, st.score, elapsed / TIME_LIMIT);
                if (st.score > st.bestScore) {
                    st.bestScore = st.score;
                    st.bestGenes = st.genes;
                }
                if (st.score > globalBestScore) {
                    globalBestScore = st.score;
                    globalBestGenes = st.genes;
                }
            }
        }
    }

    prune_greedy(globalBestGenes, globalBestScore);
    for (int r = 0; r < 40; r++)
        micro_sa_block(globalBestGenes, globalBestScore, 1.0);

    bool firstOut = true;
    for (int i = 0; i < ncand; i++) {
        if (globalBestGenes[i] > 0) {
            int x = cand[i].first, y = cand[i].second, g = globalBestGenes[i];
            if (!firstOut) cout << ' ';
            cout << x << ' ' << y << ' ' << DIR_CHAR[g - 1];
            firstOut = false;
        }
    }
    if (firstOut) {
        bool printed = false;
        for (const Robot& r : robots) {
            int p = pos2cand[posIdx(r.x, r.y)];
            if (p >= 0) {
                cout << r.x << ' ' << r.y << ' ' << DIR_CHAR[r.dir];
                printed = true;
                break;
            }
        }
        if (!printed) cout << "0 0 R";
    }
    cout << '\n';
    return 0;
}

