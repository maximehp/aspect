# Reserve custody, 4 December 2026

Two distinct external development-independent source packages are committed in [reserve.json](reserve.json). Neither has been rendered, converted, profiled or used to choose settings in this assignment. No plaintext reserve data, keys, URLs, identifying metadata or asset-specific tests belong in this tree. Developers must not search for the sources or open custody storage. All distributed inputs including the former v1 held pair are development.

The appointed custodian alone may use the private local directory named AspectCustody199 under the account's Library/Application Support. Transfer that entire directory privately to an independent custodian before an independent trial. Keep the public commitment file separately witnessed. Do not package the directory, put it in developer backups, or transmit it through chat. No external transfer has occurred. The owner-only directory contains the private acquisition procedure, encrypted packages and keys on the same host. A same-account process, operator, backups or service logs could reveal them. This provides procedural separation and tamper evidence. Independent secrecy, prior unfamiliarity, independent backup, authenticated timing and resistance to rollback are **unverified**. The curator had access to the public catalog, candidate pool, selection procedure and keys. Random selection and suppressed identity output reduce accidental disclosure. They cannot prove ignorance. These sources could be familiar from public use. Selection and admission are conditional on independent review.

## Integrity and transfer

Each independent random ID binds an AES-256-GCM record as ASCII associated data. The first 12 bytes are the nonce. Decryption gives an eight-byte big-endian length, that many bytes of sorted JSON, then the original archive. The public commitment is SHA-256 of those exact JSON bytes, including a private random 256-bit salt, original source locator, attribution, acquisition time and archive digest. The second public digest covers the encrypted file. The private selector sampled without replacement from other external environments, checked attached permissions and source membership, verified archive CRCs and compared two HTTPS acquisitions byte for byte. Acquisition does not authenticate authorship beyond the provider. The one-use test used only synthetic bytes.

Custodian commands require Python and cryptography (tested 50.0.2). On isolated storage record receipt of the private directory, recheck both entries with the first command and witness the public commitments, access roster, software digests, any known exposure and sealed status. Keep keys separately controlled after transfer. No rendering during transfer.

```
python3 custody.py PRIVATE_DIRECTORY
python3 test_custody.py
python3 custody.py PRIVATE_DIRECTORY --graduate OPAQUE_ID --freeze SIGNED_FREEZE_RECORD
```

## One use

1. Before opening even one package, an independent operator freezes signed executable and generic conversion code hashes, parameters, common motion generation, RNG seeds, camera selection rule, quality and timing protocol, hardware, trial order, unsupported-input policy, reporting and stopping rules. Record all prior access. Arrange independent witnesses and an append-only external spent register. The tool hashes a nonempty record. Humans verify signatures, completeness and authority.
2. Select the preregistered ID. Mark it spent externally **before** running the last command. It also creates an exclusive local spent marker before exporting plaintext only into private storage. Never reset it, including after crashes or an invalid trial. On disclosure, suspected exposure or failed admission, retire the affected ID immediately and log why. Preserve adverse results. Never select a replacement based on results.
3. The independent operator verifies private provenance, license, overlap, conversion support and exact hashes. Run frozen engines without developer tuning. Keep raw evidence, conversion failures, reference uncertainty and deviations. A needed special conversion, asset-specific adjustment or settings change invalidates the held trial. Disclose this and graduate to development before repairs. Do not infer applicability of today's two preset adapters to unseen inputs.
4. After the one evaluation or an invalidation, record retirement and evidence in the central register. Release identity and appropriately licensed artifacts only under separate authorization. Subsequent work on that input is development. Leave unopened IDs sealed. Commission fresh independent sources before any new generalization claim.

Independent custody, an externally witnessed freeze, generic admission, actual evaluation and graduation are missing future steps. Local verification closes only acquisition and seal readback.
