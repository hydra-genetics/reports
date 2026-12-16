# Changelog

## [2.6.1](https://github.com/hydra-genetics/reports/compare/v2.6.0...v2.6.1) (2026-12-16)


### Bug Fixes

* keep the cnv report plots at the top when the results table is tall ([#227](https://github.com/hydra-genetics/reports/issues/227)) ([2fd666d](https://github.com/hydra-genetics/reports/commit/2fd666de74dadd86bee11b1b93a20928cc5bda66))

## [2.6.0](https://github.com/hydra-genetics/reports/compare/v2.5.1...v2.6.0) (2026-12-15)


### Features

* add sample summary box and purecn sex to the cnv html report ([#224](https://github.com/hydra-genetics/reports/issues/224)) ([5f1b915](https://github.com/hydra-genetics/reports/commit/5f1b9154696246567ed51dd305dc3e6bf14050e6))

## [2.5.1](https://github.com/hydra-genetics/reports/compare/v2.5.0...v2.5.1) (2026-12-02)


### Bug Fixes

* filter somatic variants on highlighted annotation genes instead … ([b3b5244](https://github.com/hydra-genetics/reports/commit/b3b524445ca821d4e14d7a6518259dabd41569e9))
* filter somatic variants on highlighted annotation genes instead of cancer gene list ([1da0e50](https://github.com/hydra-genetics/reports/commit/1da0e5037387fc58475684af6ef520e814295a0b))

## [2.5.0](https://github.com/hydra-genetics/reports/compare/v2.4.4...v2.5.0) (2026-11-27)


### Features

* show somatic variants in the cnv html report chromosome view ([#218](https://github.com/hydra-genetics/reports/issues/218)) ([7ed3e82](https://github.com/hydra-genetics/reports/commit/7ed3e82eedbb325aa01654451c86cf04409e6853))

## [2.4.4](https://github.com/hydra-genetics/reports/compare/v2.4.3...v2.4.4) (2026-11-09)


### Bug Fixes

* mark html report templates as ancient to avoid reruns from template mtimes ([#215](https://github.com/hydra-genetics/reports/issues/215)) ([7a483b7](https://github.com/hydra-genetics/reports/commit/7a483b7746c21f6756fb9f22fee2c0644c10f634))

## [2.4.3](https://github.com/hydra-genetics/reports/compare/v2.4.2...v2.4.3) (2026-10-28)


### Bug Fixes

* show the live CNV type and adjusted CN in the table hover ([64bfe0e](https://github.com/hydra-genetics/reports/commit/64bfe0e4eec3c201503e6d6b494db71b70c49da9))
* show the live CNV type and adjusted CN in the table hover ([6f1ef4e](https://github.com/hydra-genetics/reports/commit/6f1ef4e41cadd17d3996f6d14ad3630bb195d697))

## [2.4.2](https://github.com/hydra-genetics/reports/compare/v2.4.1...v2.4.2) (2026-10-27)


### Bug Fixes

* show all genes when the CNV table filter is off and keep genes rescued by another caller ([#209](https://github.com/hydra-genetics/reports/issues/209)) ([8a1bb56](https://github.com/hydra-genetics/reports/commit/8a1bb56ac6cce9d94c387d836ead889b5d932b31))

## [2.4.1](https://github.com/hydra-genetics/reports/compare/v2.4.0...v2.4.1) (2026-10-21)


### Bug Fixes

* filter the entire row and not just the gene name ([#206](https://github.com/hydra-genetics/reports/issues/206)) ([c15b216](https://github.com/hydra-genetics/reports/commit/c15b216c235d58d1d9319c4ff091fad9f7f5ea73))
* filter the entire row and not just the gene name ([#206](https://github.com/hydra-genetics/reports/issues/206)) ([ec78808](https://github.com/hydra-genetics/reports/commit/ec788088081320ee3dfc0e439a42aff2d98315f5))

## [2.4.0](https://github.com/hydra-genetics/reports/compare/v2.3.1...v2.4.0) (2026-10-21)


### Features

* filter displayed genes by the VCF they were annotated from ([#202](https://github.com/hydra-genetics/reports/issues/202)) ([82e3f42](https://github.com/hydra-genetics/reports/commit/82e3f424c843fcf4ef8dbe9ba991db741cc867a2))

## [2.3.1](https://github.com/hydra-genetics/reports/compare/v2.3.0...v2.3.1) (2026-10-19)


### Bug Fixes

* apply the report's tumor cell content to Adjusted CN after a baseline change ([#198](https://github.com/hydra-genetics/reports/issues/198)) ([aba487c](https://github.com/hydra-genetics/reports/commit/aba487cd8e74f43e587c57a055e3928361dec9e8))
* show ichorCNA tumor content with two decimals in the general report ([#199](https://github.com/hydra-genetics/reports/issues/199)) ([d88840b](https://github.com/hydra-genetics/reports/commit/d88840bcce3e256f48b1513c65d085bc72484962))

## [2.3.0](https://github.com/hydra-genetics/reports/compare/v2.2.5...v2.3.0) (2026-10-13)


### Features

* show pathology, PureCN and ichorCNA purity and ploidy in report headers (and handle no TC) ([#195](https://github.com/hydra-genetics/reports/issues/195)) ([248db23](https://github.com/hydra-genetics/reports/commit/248db235d08674081d3d2dfcacc83ad9752f2297))
* show pathology, PureCN and ichorCNA purity and ploidy in report… ([86ec6b7](https://github.com/hydra-genetics/reports/commit/86ec6b731998f651cb2b16a810aae6e370a6dd37))

## [2.2.5](https://github.com/hydra-genetics/reports/compare/v2.2.4...v2.2.5) (2026-10-09)


### Bug Fixes

* Fix report version ([09baddb](https://github.com/hydra-genetics/reports/commit/09baddbd04ce06dc7251dd3a0cca9998fcb631de))
* show the correct module version in the CNV report footer ([7c1609a](https://github.com/hydra-genetics/reports/commit/7c1609aa36d224f7917f245885c75ba9357874dd))

## [2.2.4](https://github.com/hydra-genetics/reports/compare/v2.2.3...v2.2.4) (2026-10-09)


### Bug Fixes

* In Gene focus mode use chrom pos on X-axis and hovering and keep zoom when changing callers ([#189](https://github.com/hydra-genetics/reports/issues/189)) ([9cbb1d9](https://github.com/hydra-genetics/reports/commit/9cbb1d91eac6d4e18bc970d712ccb8373d8d019c))
* In Gene focus mode use chrom pos on X-axis and hovering and keep… ([96eeaba](https://github.com/hydra-genetics/reports/commit/96eeabac3a2cc8f1125981af10f9a91f66585bef))

## [2.2.3](https://github.com/hydra-genetics/reports/compare/v2.2.2...v2.2.3) (2026-09-25)


### Bug Fixes

* use header names instead of positional column index ([#186](https://github.com/hydra-genetics/reports/issues/186)) ([f22a6c7](https://github.com/hydra-genetics/reports/commit/f22a6c717f79d214449c8232bb0549fa64cf41c5))

## [2.2.2](https://github.com/hydra-genetics/reports/compare/v2.2.1...v2.2.2) (2026-09-22)


### Bug Fixes

* column overlap on small screens ([#183](https://github.com/hydra-genetics/reports/issues/183)) ([bdfbf30](https://github.com/hydra-genetics/reports/commit/bdfbf30b6dbef8f04bb735ae018d9427b65e59ea))
* column overlap on small screens ([#183](https://github.com/hydra-genetics/reports/issues/183)) ([#184](https://github.com/hydra-genetics/reports/issues/184)) ([1d51abd](https://github.com/hydra-genetics/reports/commit/1d51abdea9a55b062e7ec1eb25fe39721c73639e))

## [2.2.1](https://github.com/hydra-genetics/reports/compare/v2.2.0...v2.2.1) (2026-09-09)


### Bug Fixes

* Ploidy rounding to one decimal ([#180](https://github.com/hydra-genetics/reports/issues/180)) ([379f099](https://github.com/hydra-genetics/reports/commit/379f099ba45e5111afa20d61c8a64342ff7ae261))
* Ploidy rounding to one decimal ([#180](https://github.com/hydra-genetics/reports/issues/180)) ([bf7b22d](https://github.com/hydra-genetics/reports/commit/bf7b22d3001b88d28b0de59ab6547518f6ff8c73))

## [2.2.0](https://github.com/hydra-genetics/reports/compare/v2.1.0...v2.2.0) (2026-08-18)


### Features

* Added Ploidy option for baseline shifts and restructured GUI options ([#176](https://github.com/hydra-genetics/reports/issues/176)) ([858e6e0](https://github.com/hydra-genetics/reports/commit/858e6e07349d9ea138231d67b5c6c13028c819bc))

## [2.1.0](https://github.com/hydra-genetics/reports/compare/v2.0.0...v2.1.0) (2026-08-12)


### Features

* added ploidy option and restructured GUI options ([#172](https://github.com/hydra-genetics/reports/issues/172)) ([9bc6f94](https://github.com/hydra-genetics/reports/commit/9bc6f94e701940a976fe1eab10dfe75a55ba5ebe))

## [2.0.0](https://github.com/hydra-genetics/reports/compare/v1.3.0...v2.0.0) (2026-07-24)


### ⚠ BREAKING CHANGES

* The segment filtering is now calculated in the report itself instead of ahead of time so that the table can be updated when the plots are adjusted. This is now done using a new filter yaml input file to the report. Thereby, the filtered input file is also removed from the rule.

### Features

* add a rule and script for xlsx variant report ([#165](https://github.com/hydra-genetics/reports/issues/165)) ([55dd295](https://github.com/hydra-genetics/reports/commit/55dd295e83fff9e91336122db79493e44716d001))
* Update table ([#168](https://github.com/hydra-genetics/reports/issues/168)) ([6e18767](https://github.com/hydra-genetics/reports/commit/6e18767271645e34bfff708f6b7fb81e876c5b81))


### Bug Fixes

* use typing generics instead of __future__ annotations in compile_xlsx_report ([#167](https://github.com/hydra-genetics/reports/issues/167)) ([b51214e](https://github.com/hydra-genetics/reports/commit/b51214e16a759217f994405a1bc1fab3df55c037))

## [1.3.0](https://github.com/hydra-genetics/reports/compare/v1.2.0...v1.3.0) (2026-06-15)


### Features

* Cnv report table fix and improved out-of-range indications ([c3fd09d](https://github.com/hydra-genetics/reports/commit/c3fd09d7886d42ae78ed6b878831fc9d7699b0f1))

## [1.2.0](https://github.com/hydra-genetics/reports/compare/v1.1.1...v1.2.0) (2026-06-02)


### Features

* mark amplifications and hom deletions in red ([16aa697](https://github.com/hydra-genetics/reports/commit/16aa697323aeea523d609ffde67aa193d1e88be8))
* Seg outside plot ([1b35893](https://github.com/hydra-genetics/reports/commit/1b35893668477efbc4c2c3209d379db772b9f6a2))


### Bug Fixes

* filter very small red segments ([3f9c500](https://github.com/hydra-genetics/reports/commit/3f9c500261831e4cd2e06b0c9fcf25f0a0233363))
* merge confict ([6f485c3](https://github.com/hydra-genetics/reports/commit/6f485c3a6f3f91945cf1050b57de23bce4fe2edc))
* no minimium width for reg segments ([4314a37](https://github.com/hydra-genetics/reports/commit/4314a37c945436c1f9ddc5f1ccd6ecc375e5d825))
* thinner left panel in general report adapted for smaller screens ([#159](https://github.com/hydra-genetics/reports/issues/159)) ([01d8631](https://github.com/hydra-genetics/reports/commit/01d8631adecd5c71ec599791467bb41d92fdd413))

## [1.1.1](https://github.com/hydra-genetics/reports/compare/v1.1.0...v1.1.1) (2026-04-08)


### Bug Fixes

* remove repeated zoom and animation variables ([#152](https://github.com/hydra-genetics/reports/issues/152)) ([#153](https://github.com/hydra-genetics/reports/issues/153)) ([e81eb6a](https://github.com/hydra-genetics/reports/commit/e81eb6aec166c3ab0eed9ef09be60c96e2177757))

## [1.1.0](https://github.com/hydra-genetics/reports/compare/v1.0.3...v1.1.0) (2026-03-31)


### Features

* add mouse wheel zooming ([#147](https://github.com/hydra-genetics/reports/issues/147)) ([860f7b2](https://github.com/hydra-genetics/reports/commit/860f7b20f63fadb3c4c12e699905b06f78a331e1))
* added highlightning of cancer genes with different colors ([ec8d590](https://github.com/hydra-genetics/reports/commit/ec8d590f0f0ecc4f8b6b488ed550b077053740fe))
* added highlightning of cancer genes with different colors ([9d1e7f6](https://github.com/hydra-genetics/reports/commit/9d1e7f6a9b55c14b22a305795e32bd5235126943))
* make it possible to highlight based on annotation ([da200da](https://github.com/hydra-genetics/reports/commit/da200da0bdb6652b24858d6664a20def2c0b336b))
* make the cancer annotations clickable ([7b31c3a](https://github.com/hydra-genetics/reports/commit/7b31c3a864ab0e6bdea7293b6fbd994192f43ada))


### Bug Fixes

* bugfix of error bars when simulate purity was combine with a negative offset ([a6d2fdc](https://github.com/hydra-genetics/reports/commit/a6d2fdc4a3c87163aabf61f2c5f55de1a92c216d))
* improvements in colors and legend handling ([42f3c66](https://github.com/hydra-genetics/reports/commit/42f3c66797f74b7640af750cb55b656f29b82b1d))
* only show cancer genes when box is ticked ([9d011ae](https://github.com/hydra-genetics/reports/commit/9d011aef6895701f80997a4ba27abc0d4d409165))
* Resolved merge conflicts from main regarding report version ([470f8f5](https://github.com/hydra-genetics/reports/commit/470f8f582198fb9eb676b30366bd51615c793a0a))

## [1.0.3](https://github.com/hydra-genetics/reports/compare/v1.0.2...v1.0.3) (2026-03-18)


### Bug Fixes

* browser pixelation issues ([bac02a1](https://github.com/hydra-genetics/reports/commit/bac02a1ff1a049c65f529fd84185f9743f110cf9))
* browser pixelation issues ([#144](https://github.com/hydra-genetics/reports/issues/144)) ([2de0379](https://github.com/hydra-genetics/reports/commit/2de03792125128ed1e15dbee0e7094f5238e2284))
* cnv_report issues ([0049888](https://github.com/hydra-genetics/reports/commit/0049888f5f0a1d93b2a945ea3459303ab20ff005))

## [1.0.2](https://github.com/hydra-genetics/reports/compare/v1.0.1...v1.0.2) (2026-03-17)


### Bug Fixes

* cnv_report issues ([0049888](https://github.com/hydra-genetics/reports/commit/0049888f5f0a1d93b2a945ea3459303ab20ff005))

## [1.0.1](https://github.com/hydra-genetics/reports/compare/v1.0.0...v1.0.1) (2026-03-16)


### Bug Fixes

* **cnv_html_report:** bugfix of NaN breaking figures and better data point visibility ([#133](https://github.com/hydra-genetics/reports/issues/133)) ([#134](https://github.com/hydra-genetics/reports/issues/134)) ([f068276](https://github.com/hydra-genetics/reports/commit/f068276145b0b5b577b840293241935a73f47f57))

## [0.11.0](https://github.com/hydra-genetics/reports/compare/v0.10.1...v0.11.0) (2026-02-02)


### Features

* Cnv_html_report with Canvas, gene search and linear chr view ([#126](https://github.com/hydra-genetics/reports/issues/126)) ([6a4b756](https://github.com/hydra-genetics/reports/commit/6a4b756657c1edfdfe3d784ec942bb110f00b2c4))


### Bug Fixes

* add ONT and PACBIO ([#123](https://github.com/hydra-genetics/reports/issues/123)) ([72181ea](https://github.com/hydra-genetics/reports/commit/72181ea3fd0e2f383aaff7a974ef3f7ae72afb08))
* fix help text ([c808ad8](https://github.com/hydra-genetics/reports/commit/c808ad8db338e36ea0ea3e4b5b0647c491351d8f))
* fix help text ([457dc76](https://github.com/hydra-genetics/reports/commit/457dc76d16bee23fe341038628186475bd333ff3))
* improve handling of complex sample names by get_sample_name ([#124](https://github.com/hydra-genetics/reports/issues/124)) ([f5ff8bd](https://github.com/hydra-genetics/reports/commit/f5ff8bde067a4d10c81eb021c685fa75ef34d541))
* resolve conflicts ([b58e436](https://github.com/hydra-genetics/reports/commit/b58e4367042f3303f91d5c7461c57d51efa6c5f1))

## [0.10.1](https://github.com/hydra-genetics/reports/compare/v0.10.0...v0.10.1) (2025-05-07)


### Bug Fixes

* **cnv:** address issue with identical CNVs being ignored ([#120](https://github.com/hydra-genetics/reports/issues/120)) ([cd358e0](https://github.com/hydra-genetics/reports/commit/cd358e03dafd09d312538c828d639c262c8160ff))


## [0.10.0](https://github.com/hydra-genetics/reports/compare/v0.9.0...v0.10.0) (2025-04-08)


### Features

* Added new file type, large_file_table. Added units and reference genome to metadata. Styling, ([#117](https://github.com/hydra-genetics/reports/issues/117)) ([07e0b4d](https://github.com/hydra-genetics/reports/commit/07e0b4db31f928dae5a86bd689b3e6c18dc590a7))


### Bug Fixes

* **cnv:** bug with missing results in table ([#115](https://github.com/hydra-genetics/reports/issues/115)) ([9e386fb](https://github.com/hydra-genetics/reports/commit/9e386fb36b3bea8ccc773a958a04b1a562d8f58d))

## [0.9.0](https://github.com/hydra-genetics/reports/compare/v0.8.0...v0.9.0) (2025-03-21)


### Features

* resolve environment variables when parsing multiqc config ([50311b2](https://github.com/hydra-genetics/reports/commit/50311b2b571f6c33e1399301c5c2dfd0992351b8))


### Bug Fixes

* **Snakemake:** remove trailing comment that breaks local git ([#111](https://github.com/hydra-genetics/reports/issues/111)) ([ba1edef](https://github.com/hydra-genetics/reports/commit/ba1edef1a916b4820e76bf8edb07c4f201562c49))

## [0.8.0](https://github.com/hydra-genetics/reports/compare/v0.7.0...v0.8.0) (2025-02-14)


### Features

* **cnv:** replace chromosome and start with position ([#105](https://github.com/hydra-genetics/reports/issues/105)) ([#106](https://github.com/hydra-genetics/reports/issues/106)) ([118d62e](https://github.com/hydra-genetics/reports/commit/118d62ead0e3c3cbd42d4be9680b024248b29adc))

## [0.7.0](https://github.com/hydra-genetics/reports/compare/v0.6.1...v0.7.0) (2025-02-11)


### Features

* **cnv:** ability to manually adjust tumor cell content in plots ([#96](https://github.com/hydra-genetics/reports/issues/96)) ([fbeec94](https://github.com/hydra-genetics/reports/commit/fbeec94cc83815d08155ba1887c30948d083495d))
* **cnv:** better help section ([#100](https://github.com/hydra-genetics/reports/issues/100)) ([088911a](https://github.com/hydra-genetics/reports/commit/088911adce16dbb6d5230bd06c5fa4174e9bbe00))

## [0.6.1](https://github.com/hydra-genetics/reports/compare/v0.6.0...v0.6.1) (2025-01-24)


### Bug Fixes

* General report bugfixes. Handle empty files, remove duplicate analysis date ([#97](https://github.com/hydra-genetics/reports/issues/97)) ([7afc54a](https://github.com/hydra-genetics/reports/commit/7afc54a6bbcb560776857a8db6f44feedec5cd5e))

## [0.5.0](https://github.com/hydra-genetics/reports/compare/v0.4.2...v0.5.0) (2024-09-19)


### Features

* add jumble to reports module ([#80](https://github.com/hydra-genetics/reports/issues/80)) ([6a0bbc5](https://github.com/hydra-genetics/reports/commit/6a0bbc5a73360ce2720c186bc147b1f173dfc3d7))


### Bug Fixes

* rendering issue of summarised log2 ratios when changing caller ([6a0bbc5](https://github.com/hydra-genetics/reports/commit/6a0bbc5a73360ce2720c186bc147b1f173dfc3d7))

## [0.4.2](https://github.com/hydra-genetics/reports/compare/v0.4.1...v0.4.2) (2024-09-09)


### Bug Fixes

* table filtering issue ([#75](https://github.com/hydra-genetics/reports/issues/75)) ([#76](https://github.com/hydra-genetics/reports/issues/76)) ([05e9984](https://github.com/hydra-genetics/reports/commit/05e9984eab0dcaa75d442572bbadaf14ed3b2807))

## [0.4.1](https://github.com/hydra-genetics/reports/compare/v0.4.0...v0.4.1) (2024-02-02)

This is a bugfix release that addresses two things related to the additional tables in the CNV report: wildcards in the path definition now works as expected and empty tables are handled in a better way. See the [documentation](https://hydra-genetics-reports.readthedocs.io/en/latest/reports/#additional-tables) for more details.

### Bug Fixes

* allow for empty tables if header is defined ([d0d778e](https://github.com/hydra-genetics/reports/commit/d0d778e198dadd461bf28c84ef17d16216d62174))
* allow wildcards in extra_table path ([#67](https://github.com/hydra-genetics/reports/issues/67)) ([d0d778e](https://github.com/hydra-genetics/reports/commit/d0d778e198dadd461bf28c84ef17d16216d62174))

## [0.4.0](https://github.com/hydra-genetics/reports/compare/v0.3.1...v0.4.0) (2024-01-30)

The CNV report now accepts TSV files that will be displayed as tables in the final report. See the [documentation](https://hydra-genetics-reports.readthedocs.io/en/latest/reports/#additional-tables) for more information on how to use this functionality.

### Features

* support for adding tsv tables ([#63](https://github.com/hydra-genetics/reports/issues/63)) ([#64](https://github.com/hydra-genetics/reports/issues/64)) ([bcf47d3](https://github.com/hydra-genetics/reports/commit/bcf47d395853db8452d2a73b95e39017c38d30f4))


### Bug Fixes

* pin pulp to version &lt;2.8.0 for snakemake <8.1.2 ([bcf47d3](https://github.com/hydra-genetics/reports/commit/bcf47d395853db8452d2a73b95e39017c38d30f4))

## [0.3.1](https://github.com/hydra-genetics/reports/compare/v0.3.0...v0.3.1) (2024-01-12)

This is a bug fix release that addresses a bug in the CNV report when toggling callers. In certain cases it could happen that data points wouldn't update properly when changing the caller for which results should be displayed. In addition to this, quickly going back and forth between callers could result in the plots not rendering correctly. These issues have now been fixed.

### Bug Fixes

* address transition bugs when toggling callers ([#57](https://github.com/hydra-genetics/reports/issues/57)) ([1154903](https://github.com/hydra-genetics/reports/commit/1154903f7cc86b8f575eed48f3683054fa33a644))

## [0.3.0](https://github.com/hydra-genetics/reports/compare/v0.2.0...v0.3.0) (2024-01-08)

This release contains quite a few updates. Since the module currently only contains the CNV report, all changes are related to this. Perhaps the most significant of these changes is that the report template files are now accessed from the reports module itself, so it is no longer necessary to include the template in the parent workflow. Information on how to customize the template is included in [the documentation](https://hydra-genetics-reports.readthedocs.io/en/latest/reports/).

Previously it was not possible to view the resulting reports without a working internet connection, but now all external dependencies have been integrated into the report. The only requirement is a reasonably modern web browser.

An attempt to improve the performance of the plotting in the CNV report has been done. Now, if there are more than a certain number of points being displayed per chromosome (currently 300), the data is binned to display the median &pm; 1 standard deviation. For the VAF-plots it makes an attempt to detect whether the distribution within a bin is bimodal, in which case it plots two values: one representing values &gt; 0.5 and one representing values &leq; 0.5. Zooming in so that the number of points are fewer than this limit will result in all points being shown, both in the case of the log<sub>2</sub> ratio and the VAF.

### Features

* add template version check ([#46](https://github.com/hydra-genetics/reports/issues/46)) ([dd780f0](https://github.com/hydra-genetics/reports/commit/dd780f0efc0236584b8fdee91bbd0853ab0ee677))
* embed external dependencies ([#51](https://github.com/hydra-genetics/reports/issues/51)) ([55a05bd](https://github.com/hydra-genetics/reports/commit/55a05bd77a690beb065b7204db881f6baaf5adaa))
* improve plotting performance ([#42](https://github.com/hydra-genetics/reports/issues/42)) ([87f9542](https://github.com/hydra-genetics/reports/commit/87f9542539c7589de9336a7a275aa025e92fff4f))
* use template directly from the reports repo ([#48](https://github.com/hydra-genetics/reports/issues/48)) ([7848269](https://github.com/hydra-genetics/reports/commit/7848269f43444fc55091139b37ebf34568417e32))


### Bug Fixes

* **cnv:** bug in checking input keys ([#49](https://github.com/hydra-genetics/reports/issues/49)) ([af34098](https://github.com/hydra-genetics/reports/commit/af340981e520e6e95f9649622d6b8e1e94ebce9a))
* handle huge csv files ([#43](https://github.com/hydra-genetics/reports/issues/43)) ([73c9043](https://github.com/hydra-genetics/reports/commit/73c904387f0c40c54c62dd2676b58534015644ab))
* optimise transitions in plots ([#45](https://github.com/hydra-genetics/reports/issues/45)) ([651c8c0](https://github.com/hydra-genetics/reports/commit/651c8c0d5fee3506707237374855e0123fceca89))

## [0.2.0](https://github.com/hydra-genetics/reports/compare/v0.1.0...v0.2.0) (2023-09-21)


### Features

* add cytoband information to chromosome plot ([#35](https://github.com/hydra-genetics/reports/issues/35)) ([620cae5](https://github.com/hydra-genetics/reports/commit/620cae58ac35abcb102487039cebe3bb2ff170ee))
* limit maximum zoom in chromosome plot ([#31](https://github.com/hydra-genetics/reports/issues/31)) ([9aed5a1](https://github.com/hydra-genetics/reports/commit/9aed5a1a4a99e62428872a710828c5d3e87f2aab))


### Bug Fixes

* add tc-file to cnv_html_report input to avoid that it is removed ([#39](https://github.com/hydra-genetics/reports/issues/39)) ([b891111](https://github.com/hydra-genetics/reports/commit/b891111a835ffdd201ce405151014f11ff545ede))
* issue with zooming into region with no data ([#30](https://github.com/hydra-genetics/reports/issues/30)) ([1107449](https://github.com/hydra-genetics/reports/commit/11074497e57652c3d2116260ae0642f3989fb88b))
* update chromosome lengths properly ([#32](https://github.com/hydra-genetics/reports/issues/32)) ([d8b41c8](https://github.com/hydra-genetics/reports/commit/d8b41c80dddf9817f73849908c66bf005d0cc600))
* wrap gene names in table ([#37](https://github.com/hydra-genetics/reports/issues/37)) ([11d6c3a](https://github.com/hydra-genetics/reports/commit/11d6c3a9dd1e22352f0c7021b352e8049ed2c175))

## 0.1.0 (2023-06-02)


### Features

* add CNV VCF support ([2312e8f](https://github.com/hydra-genetics/reports/commit/2312e8f3d1c4ba287fced98467cccebcd42fe365))
* add support for a germline vcf ([abd7ad3](https://github.com/hydra-genetics/reports/commit/abd7ad34d64a45196605bb62080ffe1c572c017a))
* supply bed file with annotations for chromosome plot ([91daf6b](https://github.com/hydra-genetics/reports/commit/91daf6bc9b199b5e38c8d7c80d2cd27215f1d9c0))


### Bug Fixes

* correct errors introduced by prettier ([a4a3c7e](https://github.com/hydra-genetics/reports/commit/a4a3c7e3402d2c0f9b1c9b3ecd158592427c4c8c))
* crash when CNVs had more than one gene ([e3166fc](https://github.com/hydra-genetics/reports/commit/e3166fcf2246d6fe813ea484dde4b8c42b2e74ab))
* don't generate copy rules if used as module ([88e7941](https://github.com/hydra-genetics/reports/commit/88e79419600e66c4c1ba20f003b61fd7e5ede6d0))
* faulty coordinates for annotations with same name ([bde1576](https://github.com/hydra-genetics/reports/commit/bde15767469b367857b3cbd5a171119e6a1c3363))
* incorrect ratio file for GATK ([41b44eb](https://github.com/hydra-genetics/reports/commit/41b44eba3548e3059f5768e78b65af35d3d87b22))
* issue with updates when changing chromosomes ([ea04e73](https://github.com/hydra-genetics/reports/commit/ea04e738e04469f1c4edbed02c4a81a2a673ab89))


### Miscellaneous Chores

* release 0.1.0 ([#16](https://github.com/hydra-genetics/reports/issues/16)) ([e02f7e2](https://github.com/hydra-genetics/reports/commit/e02f7e29e77b2b710fee3a6926ce57b05fd7590f))
