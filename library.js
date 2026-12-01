// library.js
mergeInto(LibraryManager.library, {
  js_vcf_line_callback: function(ptr) {
    // 確実にWasm Runtime Module経由で文字列化し、Workerの関数へブリッジ
    if (Module && typeof Module.js_vcf_line_callback === 'function') {
        Module.js_vcf_line_callback(ptr);
    }
  },
  js_protein_line_callback: function(ptr) {
    // 🎯【一撃修正】Worker側のグローバル配列にデータを貯めるため、Module経由でリレーさせる
    if (Module && typeof Module.js_protein_line_callback === 'function') {
        Module.js_protein_line_callback(ptr);
    }
  }
});
