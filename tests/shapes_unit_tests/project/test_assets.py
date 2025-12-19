from copy import deepcopy

import pytest

from shapes.project.assets import Assets, Index


class DummyIndex(Index):
    def __init__(self, file_name, path, url: str | None = None):
        self._index = {}

    def save(self):
        pass

    def ensure_asset_cached(self, asset_dir, asset):
        del asset_dir
        return asset


@pytest.fixture
def local_index():
    local_index = DummyIndex("", "")
    local_index._index = {
        "forcefields": [
            {
                "name": "CHARMM36",
                "remote": [
                    {
                        "fname": "CHARMM36.itp",
                        "hash": "62f594492237d62efa7026fc748e2e5c8c472a5ade0713d2d556fee6cd82070e",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/forcefields/CHARMM36.itp",
                    }
                ],
            }
        ],
        "ions": [
            {
                "name": "CLA",
                "remote": [
                    {
                        "fname": "CLA.gro",
                        "hash": "11b80ced7f477f3b48624dff40d504f36143636b2ae9c052a17e3d1b8765eb2d",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/CLA/CLA.gro",
                    },
                    {
                        "fname": "CLA.itp",
                        "hash": "5838b6f08c5f5d19d750f7c097beca243bdf52da86b739845ad4d95b538eb0ae",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/CLA/CLA.itp",
                    },
                ],
            },
            {
                "name": "BRA",
                "remote": [
                    {
                        "fname": "BRA.itp",
                        "hash": "e85d274de5d57eec8be4fad3d5f3e5e3e3b821654e1286789156a439a0581365",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/BRA/BRA.itp",
                    },
                    {
                        "fname": "BRA.gro",
                        "hash": "7e02cf1d6f1b05293b052878ffb6b6e6c6d16ef518ed258f20f1df8c55bbbd8e",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/BRA/BRA.gro",
                    },
                ],
            },
        ],
        "lipids": [
            {
                "name": "DOPC",
                "remote": [
                    {
                        "fname": "DOPC.gro",
                        "hash": "34568a73797d45da505cf518cd3c4881d55a615452b4941b1b5ce6e9af6eff1f",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/lipids/DOPC/DOPC.gro",
                    }
                ],
            },
            {
                "name": "CHO",
                "remote": [
                    {
                        "fname": "chol.gro",
                        "hash": "0ae671848089c1d759981da303ab55ae017853b3a7a7e021b7df25a497a81c91",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/lipids/CHO/chol.gro",
                    }
                ],
            },
        ],
    }
    return local_index


@pytest.fixture
def remote_index():
    remote_index = DummyIndex("", "")
    remote_index._index = {
        "ions": [
            {
                "name": "NAT",
                "remote": [
                    {
                        "fname": "NAT.gro",
                        "hash": "754b67a0e268dce290e2fad340c8cc06dff0f72ced9acd52d4c3c80ec78dee1c",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/NAT/NAT.gro",
                    },
                    {
                        "fname": "NAT.itp",
                        "hash": "6065efdce3d2e4a2a165ce3f0af802ebb6cca5f74670393b323eb850b0f08c7d",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/ions/NAT/NAT.itp",
                    },
                ],
            }
        ],
        "lipids": [
            {
                "name": "CHO",
                "remote": [
                    {
                        "fname": "chol.gro",
                        "hash": "0ae671848089c1d759981da303ab55ae017853b3a7a7e021b7df25a497a81c91",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/lipids/CHO/chol.gro",
                    }
                ],
            },
            {
                "name": "POPC",
                "remote": [
                    {
                        "fname": "POPC.pdb",
                        "hash": "5629f365d153ce12bdcb6bac55c3789cb8e05fd33cdcfabe9b5fc86ba783702a",
                        "url": "https://gitlab.com/simnavi/shapespyer/-/raw/main/assets/components/lipids/POPC/POPC.pdb",
                    }
                ],
            },
        ],
    }
    return remote_index


class TestAssets:
    def test_add_asset_to_index(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)
        new_asset = {"name": "TEST"}
        ftype = "lipids"
        initial_len = len(assets.find_all(ftype, **new_asset))

        assets.add_asset_to_index(ftype, new_asset)

        new_len = len(assets.find_all(ftype, **new_asset))
        assert new_len == initial_len + 1
        assert new_asset in assets.local_index["lipids"]

    def test_sync(self, remote_index, local_index):
        starting_index = deepcopy(local_index._index)
        assets = Assets(remote_index, local_index)

        assets.sync()

        for key in starting_index.keys():
            vals1 = local_index._index[key]
            vals2 = starting_index[key]
            if vals1 == vals2:
                continue
            print(key)
            print(vals1)
            print("---------")
            print(vals2)
            print("xxxx")
            print(vals1 == vals2)
            break

        assert local_index._index == starting_index

    def test_registry(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)
        expected = {
            "forcefields": ["CHARMM36"],
            "ions": ["CLA", "BRA", "NAT"],
            "lipids": ["DOPC", "CHO", "POPC"],
        }

        result = assets.registry

        assert result == expected

    def test_find_all_no_kwargs(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)

        with pytest.raises(ValueError):
            assets.find_all("lipids")

    def test_find_all_with_match(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)

        result = assets.find_all("lipids", name="CHO")

        assert len(result) == 1
        assert result[0]["name"] == "CHO"

    def test_find_no_kwargs(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)

        with pytest.raises(ValueError):
            assets.find("lipids")

    def test_find_with_match(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)

        result = assets.find("lipids", name="DOPC")

        assert result["name"] == "DOPC"

    def test_find_no_match(self, remote_index, local_index):
        assets = Assets(remote_index, local_index)

        result = assets.find("lipids", name="INVALID")

        assert result == {}
