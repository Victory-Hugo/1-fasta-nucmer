# third_party

离线编译所用的上游源码包，由 CMake ExternalProject 校验 SHA256 后解压编译为静态库。

| 组件 | 版本 | 来源 | 许可 | SHA256 |
|---|---|---|---|---|
| minimap2 | 2.31 | https://github.com/lh3/minimap2/releases/tag/v2.31 | MIT | c1351de6319c123369c2f4f37ba0ccf18c7ace47e2b1c0a35e30056b4a3bd9c9 |
| htslib | 1.25 | https://github.com/samtools/htslib/releases/tag/1.25 | MIT/Expat + Modified BSD | 158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730 |

htslib 配置：`--disable-bz2 --disable-lzma --disable-libcurl --disable-gcs --disable-s3 --disable-plugins --without-libdeflate`（仅依赖 zlib）。
不使用 `-march=native`；aarch64 上 minimap2 以 `arm_neon=1 aarch64=1` 编译。
