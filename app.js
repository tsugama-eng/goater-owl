let consoleDiv = document.getElementById('outputConsole');
let resultBox = document.getElementById('resultFileContent');
let runBtn = document.getElementById('runBtn');

let selectedFastqFiles = []; 
let isWasmReady = false; 
let isIndexLoadedSuccessfully = false; 
let ontologyMappingContainer = null; 

let logBuffer = [];
let logTimer = null;

// サブディレクトリ配置パス定義
const SPECIES_ASSETS = {
    human: { chk: "sequences_GO_PO_DO/human_w_terms.chk", tsv: "sequences_GO_PO_DO/human_integrated.tsv" },
    mouse: { chk: "sequences_GO_PO_DO/mouse_w_terms.chk", tsv: "sequences_GO_PO_DO/mouse_integrated.tsv" },
    arabidopsis: { chk: "sequences_GO_PO_DO/arabidopsis_w_terms.chk", tsv: "sequences_GO_PO_DO/arabidopsis_integrated.tsv" },
    rice: { chk: "sequences_GO_PO_DO/rice_w_terms.chk", tsv: "sequences_GO_PO_DO/rice_integrated.tsv" },
    ecoli: { chk: "sequences_GO_PO_DO/ecoli_w_terms.chk", tsv: "sequences_GO_PO_DO/ecoli_integrated.tsv" },
    yeast: { chk: "sequences_GO_PO_DO/yeast_w_terms.chk", tsv: "sequences_GO_PO_DO/yeast_integrated.tsv" }
};

let lastProgressUpdate = 0;
function throttleProgress(text) {
    const now = performance.now();
    if (now - lastProgressUpdate > 100) { 
        if (runBtn) runBtn.textContent = text;
        lastProgressUpdate = now;
    }
}

if (consoleDiv) {
    consoleDiv.textContent = "⏳ Launching Wasm mapping engine in background... Please wait.\n";
}

const worker = new Worker('chomp_worker.js?v=' + new Date().getTime());

worker.onmessage = function(event) {
    const msg = event.data;
    if (!msg) return;

    if (msg.type === 'wasm_ready') {
        isWasmReady = true;
        printConsole(`[Engine] ${msg.data}`);
        printConsole("✨ Engine is ready. Please select your Model Species and query sequence files.\n");
        updateButtonState();
    }
    else if (msg.type === 'stdout') {
        printConsole(`[Engine] ${msg.data}`);
    } 
    else if (msg.type === 'progress') {
        throttleProgress(msg.data); 
    }
    else if (msg.type === 'error') {
        printConsole(`❌ An error occurred: ${msg.data}`);
        updateButtonState();
    }
    else if (msg.type === 'INDEX_READY') {
        printConsole("⚙️ WebAssembly heap index allocation complete.");
    }
};

// 💡 ドロップダウン選択時の非同期自動アセットロード
document.getElementById('speciesSelect').addEventListener('change', async (e) => {
    const species = e.target.value;
    const statusMsg = document.getElementById('loadingStatusMessage');
    
    if (!species) {
        isIndexLoadedSuccessfully = false;
        updateButtonState();
        return;
    }

    const assets = SPECIES_ASSETS[species];
    statusMsg.innerHTML = `<span style="color:#0056b3;">⏳ [1/2] .chk インデックスをフェッチ中...</span>`;
    if (runBtn) runBtn.disabled = true;

    try {
        // 1. インデックスのフェッチとWasmマウント
        const chkResponse = await fetch(assets.chk);
        if (!chkResponse.ok) throw new Error(`${assets.chk} のフェッチに失敗しました。`);
        const chkBuffer = await chkResponse.arrayBuffer();
        const chkArray = new Uint8Array(chkBuffer);

        worker.postMessage({
            type: 'INITIALIZE_INDEX',
            indexFile: new File([chkArray], assets.chk), 
            // kmerSize: 6,
            kmerSize: 9, 
            isFastaReference: false, 
            isProtein: true
        });

        await new Promise(resolve => {
            const checkReady = (evt) => {
                if (evt.data.type === 'INDEX_READY') {
                    worker.removeEventListener('message', checkReady);
                    resolve();
                }
            };
            worker.addEventListener('message', checkReady);
        });

        isIndexLoadedSuccessfully = true;

        // 2. オントロジー統合マッピングTSVのフェッチ
        statusMsg.innerHTML = `<span style="color:#17a2b8;">⏳ [2/2] オントロジーテーブル (${assets.tsv}) を同期中...</span>`;
        const tsvResponse = await fetch(assets.tsv);
        if (!tsvResponse.ok) throw new Error(`${assets.tsv} のフェッチに失敗しました。`);
        
        const tsvText = await tsvResponse.text();
        const lines = tsvText.split("\n");
        
        ontologyMappingContainer = {};
        let loadedCount = 0;
        
        lines.forEach(line => {
            if (!line.trim()) return; // 💡 .strip() から .trim() へ修正
            const cols = line.split("\t");
            if (cols.length < 2) return;
            
            const termId = cols[1].trim(); // 2列目の統一されたモデル生物IDが鍵
            const goTerms = cols[3] ? cols[3].trim() : "-";
            const extraTerms = cols[4] ? cols[4].trim() : "-";
            
            ontologyMappingContainer[termId] = { go: goTerms, extra: extraTerms };
            loadedCount++;
        });

        statusMsg.innerHTML = `<span style="color:#28a745;">✅ 展開完了！インデックスマウント ＆ ${loadedCount} 件のオントロジーデータが利用可能です。</span>`;
        updateButtonState();

    } catch (err) {
        statusMsg.innerHTML = `<span style="color:#d9534f;">❌ エラー: ${err.message}</span>`;
        isIndexLoadedSuccessfully = false;
        updateButtonState();
    }
});

document.getElementById('fastqFileInput').addEventListener('change', (e) => {
    if (e.target.files && e.target.files.length > 0) {
        selectedFastqFiles = Array.from(e.target.files);
        printConsole(`📂 Loaded ${selectedFastqFiles.length} query file(s).`);
        
        const previewBox = document.getElementById('fileListPreview');
        if (previewBox) {
            selectedFastqFiles.sort((a, b) => a.name.localeCompare(b.name));
            let html = `<strong style="color:#0056b3;">📋 Selected Query Files:</strong><ul style="margin:5px 0 0 0; padding-left:18px;">`;
            selectedFastqFiles.forEach(file => { html += `<li>📄 ${file.name}</li>`; });
            html += "</ul>";
            previewBox.innerHTML = html;
            previewBox.style.display = "block";
        }
    } else {
        selectedFastqFiles = [];
    }
    updateButtonState();
});

function updateButtonState() {
    if (!runBtn) return;
    if (selectedFastqFiles.length > 0 && isWasmReady && isIndexLoadedSuccessfully) {
        runBtn.disabled = false;
        runBtn.style.background = "#28a745"; 
        runBtn.style.color = "#ffffff";
        runBtn.textContent = "🚀 Run Ultra-Fast Wasm Mapping";
    } else {
        runBtn.disabled = true;
        runBtn.style.background = "#cccccc";
        runBtn.style.color = "#333333";
        runBtn.textContent = "Please select FASTQ and Species";
    }
}

function printConsole(text) {
    if (!consoleDiv) return;
    logBuffer.push(text);
    if (!logTimer) {
        logTimer = setTimeout(() => {
            consoleDiv.textContent += logBuffer.join("\n") + "\n";
            consoleDiv.scrollTop = consoleDiv.scrollHeight;
            logBuffer = [];
            logTimer = null;
        }, 100);
    }
}

// =====================================================================
// 🎬 マッピング実行 ＆ 高度オントロジーフィルタリングロジック
// =====================================================================
runBtn.addEventListener('click', async (e) => {
    e.preventDefault();
    if (selectedFastqFiles.length === 0 || !isWasmReady || !isIndexLoadedSuccessfully) return;

    const startTime = performance.now();
    runBtn.disabled = true;
    
    const kmerSize = parseInt(document.getElementById('kmerInput').value, 10) || 9; 
    const windowStep = parseInt(document.getElementById('windowStepInput').value, 10) || 3; 

    let samples = [];
    selectedFastqFiles.sort((a, b) => a.name.localeCompare(b.name));
    selectedFastqFiles.forEach(file => {
        samples.push({ name: file.name.replace(/\.(fastq|fq|fasta|fa).*/i, ""), r1: file });
    });

    printConsole(`🎬 Initialized batch mapping pipeline for ${samples.length} sample(s).`);

    let allSamplesProteinResults = "";

    for (let currentIdx = 0; currentIdx < samples.length; currentIdx++) {
        const sample = samples[currentIdx];
        printConsole(`\n🚀 [Batch: ${currentIdx + 1}/${samples.length}] Mapping sample [ ${sample.name} ]...`);

        worker.postMessage({
            type: 'MAP_SAMPLE',
            fastqR1: sample.r1,
            fastqR2: null, 
            isPairEnd: false,
            isProtein: true,
            runVariant: false,
            kmerSize: kmerSize,
            windowStep: windowStep
        });

        await new Promise(resolve => {
            const waitSample = (event) => {
                if (event.data.type === 'SAMPLE_COMPLETE') {
                    worker.removeEventListener('message', waitSample);
                    if (event.data.data.proteinAlignment) {
                        allSamplesProteinResults += event.data.data.proteinAlignment;
                    }
                    resolve();
                }
            };
            worker.addEventListener('message', waitSample);
        });
    }

    const endTime = performance.now();
    const elapsedTimeSec = ((endTime - startTime) / 1000).toFixed(1);

    printConsole(`\n🎉 Core mapping complete! Applying user thresholds and joining Ontology rows...`);

    // 🛸 ユーザー設定のフィルタ条件を取得
    const covThreshold = parseFloat(document.getElementById('filterCoverageInput').value) || 0.0;
    const hitsThreshold = parseInt(document.getElementById('filterHitsInput').value, 10) || 0;

    const rawLines = allSamplesProteinResults.split("\n");
    let finalAnnotatedResults = "Query_Protein_ID\tQuery_Length\tHit_Locus_ID\tAlignment_Meta\tQ_Cov%\tHits_Count\tGO_Terms\tOntology_Extras(DO/PO)\n";
    
    let totalReads = 0;
    let passedReads = 0;
    const metaRegex = /\(([\d.]+)\%\/([\d.]+)\%\/(\d+)\)/; // カカッコメタデータ抽出用

    for (let i = 0; i < rawLines.length; i++) {
        const line = rawLines[i].trim();
        if (!line) continue;
        
        const cols = line.split("\t");
        if (cols.length < 3) continue;

        // --- 💡 ここからご指定いただいたループ内のパース処理とフィルター結合ロジック ---
        totalReads++;
        const qId = cols[0];
        const qLen = cols[1];
        const rawHitMeta = cols[2]; // 例: "Os01g0100300(95.0%/80.2%/45){Q:...}" のようなWasm出力形式

        // 遺伝子座IDとメタカッコ部分を安全に切り分け
        const firstBracketIdx = rawHitMeta.indexOf("(");
        if (firstBracketIdx === -1) continue;
        
        const hitLocusId = rawHitMeta.substring(0, firstBracketIdx).trim();
        const metaPart = rawHitMeta.substring(firstBracketIdx);

        // カッコ内の「クエリカバレッジ」「リファレンスカバレッジ」「ヒット数」を引っこ抜く正規表現
        const metaRegex = /\(([\d.]+)\%\/([\d.]+)\%\/(\d+)\)/;
        const match = metaRegex.exec(metaPart);
        
        if (match) {
            const qCov = parseFloat(match[1]); // クエリカバレッジ (%)
            const hits = parseInt(match[3], 10); // ヒット数 (h1+h2)

            // 🛸 画面側のUIに入力された閾値（カバレッジ・ヒット数）で厳格フィルタリング
            if (qCov >= covThreshold && hits >= hitsThreshold) {
                passedReads++;

                // 選択された生物種に応じたオントロジーをメモリ内マップ（ontologyMappingContainer）からルックアップ
                let goTerms = "-";
                let extraTerms = "-";
                
                if (ontologyMappingContainer && ontologyMappingContainer[hitLocusId]) {
                    goTerms = ontologyMappingContainer[hitLocusId].go || "-";
                    extraTerms = ontologyMappingContainer[hitLocusId].extra || "-";
                }

                // ユーザーの希望する、タブ区切り＆ターム間コンマ区切りの美しいマトリクス形式に成形
                finalAnnotatedResults += `${qId}\t${qLen}\t${hitLocusId}\t${metaPart}\t${qCov}\t${hits}\t${goTerms}\t${extraTerms}\n`;
            }
        }
    } // 💡 ここが for ループの閉じ括弧（}）です。この直後に以下を上書きしてください。

    if (window.notifyOrthologMappingComplete) {
        window.lastElapsedTimeSec = elapsedTimeSec;
        window.notifyOrthologMappingComplete(finalAnnotatedResults);
    }

    // 💡 エラー修正：現在のドロップダウンの選択値（生物種キー）を安全に取得
    const selectedSpecies = document.getElementById('speciesSelect').value || "unknown";

    printConsole(`\n📊 [Filter Statistics] Species: ${selectedSpecies.toUpperCase()}`);
    printConsole(`   - Total Read Alignments: ${totalReads}`);
    printConsole(`   - Passed Strict Thresholds: ${passedReads} (Accept Rate: ${totalReads > 0 ? ((passedReads/totalReads)*100).toFixed(1) : 0}%)`);
    printConsole(`⏱️ Total Processing Time: ${elapsedTimeSec} seconds.`);

    // 画面のテキストエリア（Previewボックス）にアノテーションマトリクスの冒頭100行をレンダリング
    if (resultBox) {
        resultBox.textContent = `=== 🔬 Annotated Protein Ortholog Map (Top 100 rows preview - Processed in ${elapsedTimeSec}s) ===\n` + 
                                finalAnnotatedResults.split("\n").slice(0, 100).join("\n");
    }

    // TPM行列保存ボタン（downloadTpmBtn）の枠を流用して、美しいアノテーション付きTSVマトリクスを物理保存
    setupDownloadButton('downloadTpmBtn', finalAnnotatedResults, `${selectedSpecies}_annotated_orthologs_matrix.tsv`);
    
    // メモリ安全ガード：ページリロードを強制するアドバイザリボタンへ完全にシフト
    runBtn.textContent = "🔄 Analysis Finished! Click to refresh tab for the next run";
    runBtn.style.background = "#ffc107";
    runBtn.style.color = "#212529";
    runBtn.disabled = false;
    runBtn.removeAttribute('disabled');
    runBtn.onclick = function() { window.location.reload(); };
});

// =====================================================================
// 🔨 インデックス作成ボタン (buildIndexBtn) のクリックハンドラ
// =====================================================================
if (buildIndexBtn) {
    buildIndexBtn.addEventListener('click', (e) => {
        e.preventDefault();
        if (!isWasmReady) return;
        printConsole("⚠️ Notice: Direct building from local file is guarded under Species selection layout.");
    });
}

// =====================================================================
// 💾 ファイルダウンロード用ラッパーユーティリティ
// =====================================================================
function setupDownloadButton(btnId, content, defaultName) {
    const btn = document.getElementById(btnId);
    if (!btn) return;
    btn.disabled = false;
    btn.removeAttribute('disabled');
    btn.style.background = "#28a745"; 
    btn.style.color = "#ffffff";
    btn.onclick = function() {
        let exportContent = content;

        // 💡 downloadTpmBtn の場合、HTML側のPrefix/Suffix編集結果をリアルタイムで反映させる
        if (btnId === 'downloadTpmBtn' && typeof window.applyOrthologManipulator === 'function') {
            const transformedLines = window.applyOrthologManipulator();
            if (transformedLines && transformedLines.length > 0) {
                exportContent = transformedLines.join("\n") + "\n";
            }
        }

        const blob = (exportContent instanceof Uint8Array) 
            ? new Blob([exportContent], { type: 'application/octet-stream' })
            : new Blob([exportContent], { type: 'text/tab-separated-values;charset=utf-8;' });
            
        const link = document.createElement("a");
        link.href = URL.createObjectURL(blob);
        link.setAttribute("download", defaultName);
        document.body.appendChild(link);
        link.click();
        document.body.removeChild(link);
        printConsole(`💾 File physically saved to disk: ${defaultName}`);
    };
}

