// chomp_worker.js (生バイナリ・ゼロデコード超高速プロテイン対応版)
importScripts('chomp-owl.js');

let wasmModule = null;
let accumulatedProteinLines = [];

// C++側の最速ストリームバッファから溢れたテキストを受け取るコールバック
function _js_protein_line_callback(ptr) {
    if (wasmModule) {
        // 配列へのPush（JS文字列の += 結合による自滅を完全に防止）
        accumulatedProteinLines.push(wasmModule.UTF8ToString(ptr));
    }
}

Module.onRuntimeInitialized = function() {
    wasmModule = Module;
    Module.js_protein_line_callback = _js_protein_line_callback;
    self.postMessage({ type: 'wasm_ready', data: 'Wasm Core Runtime Engine connection successful.' });
};

self.onmessage = async function(event) {
    try {
        if (!wasmModule) return;

        // --- メッセージタイプに応じた事前データ補足 ---
        const { type, indexFile, fastqR1, fastqFile, runVariant, isProtein, kmerSize, windowStep, isBuildOnly } = event.data;
        const targetFastqFile = fastqR1 || fastqFile;

        // ⭕【安全なスコープ配置】Wasmの引数仕様（int）に合わせるため、メッセージ受信の最先頭で数値フラグを一元生成
        const isProteinFlag = isProtein ? 1 : 0;
        const runVariantFlag = runVariant ? 1 : 0;

        // ====================================================================
        // フェーズ1: インデックスのロード / オンザフライ構築 (INITIALIZE_INDEX)
        // ====================================================================
        if (type === 'INITIALIZE_INDEX') {
            if (!indexFile) {
                self.postMessage({ type: 'error', data: 'Index compilation triggered, but indexFile is missing.' });
                return;
            }

            const idxSize = indexFile.size;
            const idxPtr = wasmModule._malloc(idxSize); 
            const idxHeapView = new Uint8Array(wasmModule.HEAPU8.buffer, idxPtr, idxSize);
            const idxStream = indexFile.stream();
            const idxReader = idxStream.getReader();
            let idxOffset = 0;

            while (true) {
                const { done, value } = await idxReader.read();
                if (done) break;
                idxHeapView.set(value, idxOffset); 
                idxOffset += value.length;
            }

            const isFastaReference = /\.(fasta|fa|fna|faa)$/i.test(indexFile.name);

            let loadSuccess = false;
            
            if (isFastaReference) {
                let loadFastaFunc = wasmModule._wasm_load_fasta_stream;
                if (loadFastaFunc) {
                    loadSuccess = loadFastaFunc(idxPtr, Number(idxSize) | 0, Number(kmerSize) | 0, isProteinFlag);
                }
            } else {
                let loadIndexFunc = wasmModule._wasm_load_index_stream;
                if (loadIndexFunc) {
                    loadSuccess = loadIndexFunc(idxPtr, Number(idxSize) | 0, isProteinFlag);
                }
            }

            wasmModule._free(idxPtr); 
            if (!loadSuccess) {
                self.postMessage({ type: 'error', data: 'Reference mapping/Index loading failed.' });
                return;
            }

            // app.js側の await new Promise を突破させるため、INDEX_READY 独立を維持
            self.postMessage({ type: 'INDEX_READY' }); 

            // 「単なるインデックス事前ビルド＆保存」の場合は、Wasmにバイナリを引き渡して安全終了
            if (isBuildOnly) {
                // Wasmメモリ空間からインデックスを吸い出して app.js へダウンロードポストバックする処理を想定
                let outChunkSizePtr = wasmModule._malloc(4);
                let outTotalFileLengthPtr = wasmModule._malloc(8);
                
                let wasm_prepare_index_export = wasmModule._wasm_prepare_index_export;
                let wasm_pump_index_chunk = wasmModule._wasm_pump_index_chunk;
                
                if (wasm_prepare_index_export && wasm_pump_index_chunk) {
                    wasm_prepare_index_export();
                    let accumulatedChunks = [];
                    
                    while (true) {
                        let chunkPtr = wasm_pump_index_chunk(outChunkSizePtr, outTotalFileLengthPtr);
                        let chunkSize = wasmModule.HEAP32[outChunkSizePtr >> 2];
                        if (chunkSize === 0 || !chunkPtr) break;
                        
                        let chunkData = new Uint8Array(wasmModule.HEAPU8.buffer, chunkPtr, chunkSize);
                        accumulatedChunks.push(new Uint8Array(chunkData));
                    }
                    
                    let totalLen = accumulatedChunks.reduce((acc, c) => acc + c.length, 0);
                    let finalIndexBinary = new Uint8Array(totalLen);
                    let offset = 0;
                    for (let c of accumulatedChunks) {
                        finalIndexBinary.set(c, offset);
                        offset += c.length;
                    }
                    
                    self.postMessage({ type: 'BUILD_INDEX_COMPLETE', data: finalIndexBinary });
                } else {
                    self.postMessage({ type: 'BUILD_INDEX_COMPLETE', data: new Uint8Array(0) });
                }
                
                wasmModule._free(outChunkSizePtr);
                wasmModule._free(outTotalFileLengthPtr);
                return;
            }
            return; // 通常のマッピングパイプラインの初期化なら、ここで一回メインに制御を戻す
        }

        // ====================================================================
        // フェーズ2: 生バイナリ・ストリーミングマッピング (MAP_SAMPLE) 完全同期版
        // ====================================================================
        if (type === 'MAP_SAMPLE') {
            if (!targetFastqFile) {
                self.postMessage({ type: 'error', data: 'Mapping triggered, but query FASTQ/FASTA file is missing.' });
                return;
            }

            wasmModule._wasm_reset_quant_counters();
            accumulatedProteinLines = [];

            // ⭕【型バインディングの絶対防御】JavaScript側の不確定な型をここで完全に32bit整数へ固定
            const safeKmerSize = parseInt(kmerSize, 10) || 9;
            const safeWindowStep = parseInt(windowStep, 10) || 1;
            const isProteinFlag = isProtein ? 1 : 0;
            const runVariantFlag = runVariant ? 1 : 0;

            const CHUNK_SIZE = 4 * 1024 * 1024; 
            const chunkPtr = wasmModule._malloc(CHUNK_SIZE);
            const chunkHeapView = new Uint8Array(wasmModule.HEAPU8.buffer, chunkPtr, CHUNK_SIZE);

            const fqStream = targetFastqFile.stream();
            const fqReader = fqStream.getReader();
            
            let leftoverBytes = new Uint8Array(0); 
            let totalProcessedBytes = 0;

            while (true) {
                const { done, value } = await fqReader.read();
                if (done) break;

                totalProcessedBytes += value.length;
                
                let combinedBytes = new Uint8Array(leftoverBytes.length + value.length);
                combinedBytes.set(leftoverBytes, 0);
                combinedBytes.set(value, leftoverBytes.length);

                let splitIdx = -1;
                if (isProteinFlag === 1) {
                    // 複数行FASTA対応：末尾から「\n>」(10, 62) の境界を探す
                    for (let i = combinedBytes.length - 2; i >= 0; i--) {
                        if (combinedBytes[i] === 10 && combinedBytes[i + 1] === 62) {
                            splitIdx = i;
                            break;
                        }
                    }
                } else {
                    splitIdx = combinedBytes.lastIndexOf(10);
                }

                if (splitIdx === -1) { 
                    leftoverBytes = combinedBytes; 
                    continue; 
                }

                let validChunkBytes = combinedBytes.subarray(0, splitIdx + 1);
                leftoverBytes = combinedBytes.subarray(splitIdx + 1);

                
                let currentPtr = chunkPtr;
                let currentView = chunkHeapView;
                
                // ⭕ 4MBを超える巨大リード行が来た場合も、プロテインの生バイト文字長(1文字1バイト)で安全に拡張
                if (validChunkBytes.length > CHUNK_SIZE) {
                    currentPtr = wasmModule._malloc(validChunkBytes.length);
                    currentView = new Uint8Array(wasmModule.HEAPU8.buffer, currentPtr, validChunkBytes.length);
                }

                currentView.set(validChunkBytes, 0);

                // ⭕ 引数の順番・数値を完全に型安全（32bit Signed Integer）としてWasmコアへ一撃転送
                wasmModule._run_chomvc_wasm_chunk(
                    currentPtr, 
                    Number(validChunkBytes.length) | 0, 
                    Number(isProteinFlag) | 0, 
                    Number(runVariantFlag) | 0, 
                    Number(safeKmerSize) | 0, 
                    Number(safeWindowStep) | 0
                );

                if (validChunkBytes.length > CHUNK_SIZE) wasmModule._free(currentPtr);

                self.postMessage({ 
                    type: 'progress', 
                    data: `⏳ Processing: ${(totalProcessedBytes / 1024 / 1024).toFixed(1)} MB` 
                });
            }

            // --- フェーズ2の While ループ終了直後（残余データ処理） ---
            // chomp_worker.js 215行目付近
            if (leftoverBytes.length > 0) {
                let finalPtr = chunkPtr;
                let finalView = chunkHeapView;
                if (leftoverBytes.length > CHUNK_SIZE) {
                    finalPtr = wasmModule._malloc(leftoverBytes.length);
                    finalView = new Uint8Array(wasmModule.HEAPU8.buffer, finalPtr, leftoverBytes.length);
                }
                finalView.set(leftoverBytes, 0);
                wasmModule._run_chomvc_wasm_chunk(
                    finalPtr, 
                    Number(leftoverBytes.length) | 0, 
                    Number(isProteinFlag) | 0, 
                    Number(runVariantFlag) | 0, 
                    Number(safeKmerSize) | 0, 
                    Number(safeWindowStep) | 0
                );
                if (leftoverBytes.length > CHUNK_SIZE) wasmModule._free(finalPtr);
            }
            wasmModule._free(chunkPtr);

            // ====================================================================
            // 🎯 Non-Stack Overflow Flat Bulk Report Collection
            // ====================================================================
            let finalReport = "";
            
            let prepareFunc = wasmModule._wasm_prepare_protein_export;
            let pumpFunc = wasmModule._wasm_pump_protein_chunk;
            
            if (prepareFunc && pumpFunc) {
                prepareFunc();
                
                let outChunkSizePtr = wasmModule._malloc(4);
                let outHasMorePtr = wasmModule._malloc(4);
                let textDecoder = new TextDecoder("utf-8");
                let reportChunks = [];
                
                while (true) {
                    let chunkPtr = pumpFunc(outChunkSizePtr, outHasMorePtr);
                    let chunkSize = wasmModule.HEAP32[outChunkSizePtr >> 2];
                    let hasMore = wasmModule.HEAP32[outHasMorePtr >> 2];
                    
                    if (chunkSize === 0 || !chunkPtr) break;
                    
                    // Directly map a clean view of the data inside the linear memory space
                    let memoryView = new Uint8Array(wasmModule.HEAPU8.buffer, chunkPtr, chunkSize);
                    // Decode text chunk directly to mitigate runtime array allocation crashes
                    reportChunks.push(textDecoder.decode(memoryView, { stream: true }));
                    
                    if (hasMore === 0) break;
                }
                
                // Final stream flush clear signal
                reportChunks.push(textDecoder.decode());
                finalReport = reportChunks.join("");
                
                wasmModule._free(outChunkSizePtr);
                wasmModule._free(outHasMorePtr);
            }

            // Post the structural alignment payload directly back to app.js
            self.postMessage({
                type: 'SAMPLE_COMPLETE',
                data: { 
                    counts: "", 
                    vcf: "",
                    proteinAlignment: finalReport 
                }
            });
            return;

        }

    } catch (err) {
        self.postMessage({ type: 'error', data: err.message });
    }
};
